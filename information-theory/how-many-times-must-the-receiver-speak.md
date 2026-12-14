# How many times must the receiver speak?
## The price of predetermined feedback opportunities at fixed blocklength

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. We use the companion notes [The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md) and [How late can the feedback arrive?](how-late-can-the-feedback-arrive.md), abbreviated [P] and [L].*

> **导读**　预先规定好通信时刻，如果只有 $`B`$ 次回传机会，一次送一位和一次送回全部历史相差多远？下面的结论只比较损失的量级，不断言两者常数相同。在有正反馈幂次的奇异信道上，无延迟时，要把消息数做到全反馈的常数倍，回传时刻数必须达到 $`(\log n)^2`$ 量级。即使每次把全部历史送回去也绕不过这条线；反过来，这么多次、每次一位就够了。若只求保住渐近幂次，时刻数比 $`\log n`$ 多一个趋于无穷的因子便足够，也必须如此。
>
> 关键不在于假定无反馈期间预测不变。接收方看见输出后会更新后验，预测当然可能变。真正的约束是：给定真消息和区间起点的历史，未来的输入行不能受本段新噪声影响。我们用一个从每个权重里删去对应字母的检验把这个约束转化成定量损失。

### 1. The round law

Fix a finite discrete memoryless channel $`W`$ with no input constraint. Delete impossible outputs. Assume singularity on the whole table: in each column $`y`$ all positive entries equal $`w_y`$. Denote by $`C`$ its capacity and $`Q`$ its unique maximizing output law, of full support. Use natural logarithms unless marked otherwise. Write
$$
 g(y)=\log(w_y/Q_y),\quad A=g-C,\quad V=Q A^2=\sigma^2>0,\quad
 K=\operatorname{cone}\{W_i/Q-1: W_i A=0\}.
$$
All rows satisfy $`W_i A\le0`$, and equality defines active rows. In real $`L^2(Q)`$ let
$$
 \Delta=\frac{\|\Pi_K(A^2)\|^2+\|\Pi_K(-A^2)\|^2}{16 V}>0,
$$
where $`\Pi_K`$ is metric projection. These are exactly the positive-dispersion singular channels of [P] on which at least one active row has information variance different from $`V`$. If $`\Delta=0`$, even no feedback is already within a constant factor by [P], and the necessity assertion below does **not** apply.

There are exactly $`n`$ forward uses, with uniform message, list size at most $`d\ge1`$, and error probability at most $`\varepsilon`$. Fix either average or maximal error. At lag $`m\in\{0,\dots,n\}`$ a noiseless return after use $`i`$ is based only on outputs through $`i`$ and first usable at forward use $`i+m+1`$. The **full** model returns every output. The **packet** and **bit** models allow at most $`B`$ distinct return times fixed before transmission; each time may return the entire output history in the packet model, but just one bit in the bit model. The times can be chosen optimally. There is no extra channel through the choice of times. Let the largest message counts be $`M_{\rm full},M_{\rm pkt},M_{\rm bit}`$ respectively and put
$$
 H=\log\frac{n+1}{m+1},\qquad
 D_{\rm pkt}=\log\frac{M_{\rm full}}{M_{\rm pkt}},\qquad
 D_{\rm bit}=\log\frac{M_{\rm full}}{M_{\rm bit}}.
$$

**Theorem.** For positive constants $`c,L`$, uniformly in $`n,m,d,B`$ and $`\varepsilon`$ in any fixed compact subinterval of $`(0,1)`$,
$$
 \boxed{\displaystyle
 c\frac{H^2}{1+H+B}-L
 \ \le\ D_{\rm pkt}\ \le\ D_{\rm bit}
 \le\ L\left(1+\frac{H^2}{1+H+B}\right).}                            \tag{1}
$$
The constants can depend on the fixed channel and the error interval. We use deterministic codes; the converse also covers independent random tapes by conditioning and bounding average success. No nonlattice assumption is needed. The result does not treat stopping times, variable forward length, a budget in expectation, or observation-dependent schedules whose silences convey information.

By [L, (2)],
$$
 R_* = nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\Delta H,\qquad
 \log(M_{\rm full}/d)=R_*+O(1),                                      \tag{2}
$$
where $`\Phi,\varphi`$ denote the standard normal distribution function and density. Thus along any sequence with $`H\to\infty`$:

* $`D=O(1)`$ if and only if $`B=\Omega(H^2)`$, for either constrained model.
* $`D=o(H)`$ if and only if $`B/H\to\infty`$.
* For $`H\ll B\ll H^2`$ with both ratios strictly separated by divergent factors, the loss has order $`H^2/B`$. No claim about the optimal multiplier is made.

For example take the disjoint union of a deterministic symbol and a four-letter erasure channel revealing its input with probability $`1/2`$. Then $`C=\log3`$ and $`\Delta=(\log 2)^2/24`$ by [P, §2]. At zero lag, $`(\log n)^{3/2}`$ predetermined opportunities preserve the full exponent but still lose a multiplicative factor $`\exp(\Theta(\sqrt{\log n}))`$ in message count, even for packets. The proof below also covers one-sided cones, unavailable active rows, and strictly inactive rows.

The proof has three parts. We first quantify the one-step shortfall of any near-optimal code and show it must visit a prescribed range of standardized scores with enough probability. Then we prove a conditional obstruction on every stretch with no new feedback. Finally we construct a one-bit tracking system with resets. Constants in estimates may change at each occurrence, and $`p`$ as a polynomial exponent can be increased. We write $`P_0(z)=(1+z^2)^{-2}`$ to avoid confusing the profile of [L] with the budget.

### 2. A price for deviating from the target

For a code let $`R=\log(M/d)`$. With $`s`$ remaining uses, the predictive output law $`q`$ is the mixture of the next rows of the compatible messages given the prefix; they have equal posterior weights by singularity. Write
$$
 \delta=q/Q-1,\quad b=-q A\ge0,\quad
 \xi_q(y)=(A(y)-\log(q_y/Q_y))/\sigma \quad(q_y>0).
$$
Use a score $`x_n=(nC-R)/\sigma+\theta`$, $`x_{s-1}=x_s+\xi_q(Y)`$, where the fixed translation $`\theta`$ is specified below. As in [L, §3], $`x_s=(sC-\log(N/d))/\sigma+\theta`$ with $`N`$ the survivor count. Define
$$
 z=x/\sqrt s,\qquad
 \delta_*(s,x)=\frac{\Pi_K(-z A^2)}{2\sigma\sqrt s}.
$$

**Barrier lemma.** There are fixed $`m_0`$ and $`\lambda>1`$ and functions $`U_s`$ for $`s=n,n-1,\ldots,m\vee m_0`$ with the following properties for $`n\ge m\vee m_0`$. At the last index $`U_s(x_s)`$ bounds conditional success from above. For bounded $`x_n/\sqrt n`$,
$$
 U_n(x_n)=\Phi\!\left(\frac{nC-R+\Delta H}{\sigma\sqrt n}\right)
                +O(n^{-1/2}).                                       \tag{3}
$$
At each earlier step and all $`x,q`$ in the model,
$$
 \begin{split}
 d_s(x,q)&=U_s(x)-E_q U_{s-1}(x+\xi_q)\ge0,\\
 d_s(x,q)&\ge c\frac{\varphi(z)}{\sqrt s}
  \big(\|\delta-\delta_*(s,x)\|^2+b\big)
       \qquad (|z|\le\sqrt{\lambda\log s}).
 \end{split}\tag{4}
$$
The constants are independent of the code and lag.

*Proof.* The slightly wider-than-$`\sqrt{\log s}`$ window will give a lower bound on local mass without assuming the code follows any particular policy. For $`m\ge m_0`$ take $`\theta=0`$. The end bound [L, (3)] can be sharpened to
$$
 \Phi(z)+L m^{-1/2}e^{-\nu z^2/2}+m^{-5/8}P_0(z)                     \tag{5}
$$
for a small fixed $`0<\nu<1`$. Indeed in the proof of [L, §2], on $`|z|\le A_1\sqrt{\log m}`$ the unit-interval sums have factors $`e^{-c z^2}+e^{-c\sqrt m|z|}`$, and both the normal comparison and its argument shift there cost $`O(m^{-1/2}e^{-c' z^2})`$ by the tilted estimate in that proof. The standardized argument after relaxation is $`-z+O(z^2/\sqrt m)`$, so the same estimate holds by taking a sufficiently large fixed moderate range in the tilted proof. The discarded count tails are bounded there by $`L m^{-1/2}(1+r^2)e^{-c r^2}`$ for $`r\ge c_1|z|`$ or by the score-deviation estimate for $`r<c_1|z|`$, as in [L, (7)]. Outside this range the crude bounds $`e^{-c z^2}+e^{-c\sqrt m|z|}`$ are dominated by $`m^{-5/8}P_0(z)`$ upon choosing $`A_1`$ and then $`m_0`$ large. This proves (5). The last $`m`$ uses are necessarily open-loop conditional on the whole prefix at the cutoff: any returns received during them were generated using only that prefix.

Let $`F`$ be exactly [L, §3], namely
$$
 F(s,x)=\Phi(z)+s^{-1/2}\varphi(z)\big[(\Delta/\sigma)\log(s/m)+h(z)\big],
$$
with $`h`$ defined there. Put $`\eta=(m/s)^{1/8}`$, $`E_\nu(z)=e^{-\nu z^2/2}`$ and
$$
 G(s,x)=F(s,x)+s^{-1/2}\big[L_0\eta E_\nu(z)+D(1-\eta)\varphi(z)\big]
               +s^{-5/8}(P_0(z)-D_0\varphi(z)).
$$
Take $`D_0`$ as in [P, (6)], then $`L_0`$ large enough to dominate (5) at $`m`$ including $`h\varphi`$ and the negative Gaussian correction. Finally take $`D`$ large. For $`\mathcal H=\partial_s-\partial_{xx}/2`$,
$$
 \mathcal H(G-F)\ge c s^{-13/8}P_0(z).                               \tag{6}
$$
The last term gives precisely this by [P]. On the other added terms the heat operator gives $`s^{-3/2}\eta`$ times
$$
 L_0 E_\nu(z)\big[-5/8+\nu/2+\nu(1-\nu)z^2/2\big]+D\varphi(z)/8,
$$
nonnegative for large $`D`$ since the bracket is eventually positive at both ends.

For $`m<m_0`$, instead stop the upper induction at $`s=m_0`$. Even with full feedback, conditional success there is at most
$`\min(1,|\mathcal Y|^{m_0} e^{-m_0 C}\exp(\sigma(x_{m_0}-\theta)))`$
by the number of output words and list size. Use $`G=F_+`$ of [P, §§4–6] (logarithm $`\log s`$, no $`E_\nu`$ term) and take a sufficiently large **constant** $`\theta`$ as in [P, (13)] to dominate this bound. This is possible for any sufficiently large fixed $`m_0`$. In both cases take $`U_s=\min(1,G(s,\cdot))`$; (3) follows immediately by expansion, since the log correction differs from $`(\Delta/\sigma) H`$ by $`O(1)`$.

We justify the strict pricing in (4), including the modification of [L] for large lags. Fix
$$
 1<\lambda<\min(5/4,1/(1-\nu)).
$$
All derivatives needed for the third-order expansion in [L, (10)] have the same global polynomial-profile bounds as there: fixed-order derivatives of $`E_\nu`$ are polynomials times $`E_\nu`$, and $`\eta\le1`$ with $`s^j|\partial_s^j\eta|\le L_j\eta`$. In particular the Taylor remainders are $`O(s^{-2}(1+\log s)^p P_0(z))`$, using the uniform eighth moment of $`\xi_q`$ as in [P, (9)]. Under $`Q`$,
$$
 G(s,x)-E_QG(s-1,x+A/\sigma)
  =s^{-3/2}\varphi(z)\frac{\|\Pi_K(-z A^2)\|^2}{8\sigma^3}
       +\mathcal H(G-F)+O(s^{-2}(1+\log s)^p P_0(z)),                 \tag{7}
$$
where for the small-lag branch $`F`$ denotes the base function with $`\log s`$. For arbitrary $`q`$ subtract the change [L, (10)] in expectation:
$$
 -\frac{D(q\Vert Q)+b}{\sigma}G_1
   +\frac{\langle\delta,A^2\rangle}{2\sigma^2}G_2
   +O\big((\|\delta\|^2+b)|G_2|+\|\delta\||G_3|\big)
   +O(s^{-2}(1+\log s)^pP_0(z)),                                    \tag{8}
$$
with $`G_j=\partial_x^j G(s-1,x)`$. We use (7) minus (8) where $`G<1`$; clipping the next value can only help.

In $`|z|\le\sqrt{\lambda\log s}`$ the ratios of $`s^{-1/2}E_\nu`$ and $`s^{-5/8}P_0`$ to $`\varphi`$ are both $`O(s^{-c})`$ by the strict restrictions on $`\lambda`$. Thus $`G<1`$, $`G_1\ge c\varphi(z)/\sqrt s`$ and $`|G_j|\le L s^{-j/2}(1+\log s)^p\varphi(z)`$ for $`j=2,3`$. Since $`D(q\Vert Q)\ge c\|\delta\|^2`$, outside
$`\|\delta\|\le L(1+\log s)^p/\sqrt s`$, $`b\le L(1+\log s)^p/s`$
with suitably enlarged constants and power, the negative drift in (8) absorbs its other main terms and leaves a bound from below in (7) minus (8) of $`c\varphi(z)(\|\delta\|^2+b)/\sqrt s`$. This controls (4) since $`\|\delta_*\|=O(\sqrt{\log s/s})`$. More explicitly the adverse terms after factoring out $`\varphi(z)/\sqrt s`$ are bounded by $`L(1+\log s)^p(\|\delta\|+\|\delta\|^2+b)/\sqrt s`$; absorb the quadratic and $`b`$ terms, then use Young's inequality and enlarge the restricted range. The Taylor remainders are absorbed by (6).

Inside the restricted range the squared price follows from the quadratic in [L, (11)]. Indeed, with $`v=-z A^2/(2\sigma\sqrt s)`$, (7) minus (8) is
$$
 \frac{\varphi(z)}{\sigma\sqrt s}
 \left[\frac{\|\Pi_K v\|^2}{2}
       -\langle v,\delta\rangle+\frac{\|\delta\|^2}{2}+b\right]
 +\mathcal H(G-F)+O(s^{-2}(1+\log s)^pP_0(z)).
$$
The new derivative errors obey the stated bound because they multiply drift $`O((1+\log s)^p/s)`$ or moment changes $`O((1+\log s)^p/\sqrt s)`$. Replace inactive mass by a maximizing input law; this changes $`\delta`$ by $`O(b)`$ as in [P, §5]. The cost in the bracket is $`o(b)`$ uniformly, and for the new $`\delta'\in K`$ the projection inequality bounds the first three terms below by $`\|\delta'-\Pi_K v\|^2/2`$. Since $`\|\delta'-\delta\|^2=O(b^2)`$, this proves (4).

For completeness consider the outer region where $`G<1`$. For
$`\sqrt{\lambda\log s}\le|z|\le A_2\sqrt{\log s}`$
write $`T(z)=\varphi(z)+L_0s^{-1/2}\eta E_\nu(z)`$, omitting the extra term in the small-lag branch. The first derivative $`G_1`$ is at least $`c T(z)/\sqrt s`$. On the negative side the extra derivative is favorable; on the positive side $`G<1`$ implies
$$
 L_0s^{-1/2}\eta E_\nu(z)+s^{-5/8}P_0(z)
   \le (1+o(1))\varphi(z)/z.
$$
The loss to the derivative from $`E_\nu`$ is at most $`(\nu+o(1))\varphi(z)/\sqrt s`$, strictly below the leading term, and that from $`P_0`$ is $`O(\varphi(z)/(z^2\sqrt s))`$. Evaluating the derivatives at $`s-1`$ changes these estimates only by relative $`o(1)`$ for the individual profiles. For $`j=2,3`$ the $`P_0`$ derivative contributions are $`o(s^{-13/8}P_0)`$ and the remaining derivatives are bounded by $`L s^{-j/2}(1+\log s)^p T(z)`$. Hence (8) is bounded above, by absorption as before, by
$$
 L s^{-3/2}(1+\log s)^p T(z)+o(s^{-13/8}P_0(z))
    =o(s^{-13/8}P_0(z)).
$$
Here $`\lambda>1`$ and $`E_\nu\le1`$ suffice. For $`|z|\ge A_2\sqrt{\log s}`$ take $`A_2`$ so large that all Gaussian terms, including derivatives from $`E_\nu`$, are negligible against $`s^{-13/8}P_0(z)`$. On the positive side $`G>1`$, and on the negative side the polynomial first derivative is favorable and its higher derivatives are negligible. This proves nonnegativity by (6). Where $`G\ge1`$ the clipped comparison is immediate. This completes the barrier lemma.

### 3. Near-optimal policies must visit both sides

Use a deterministic packet code at the best size, and put $`D'=D_{\rm pkt}`$. By monotonicity and [P], [L] we have $`0\le D'\le L(1+H)`$; an optimal code has $`|x_n|/\sqrt n`$ bounded. Telescoping (4), then using (2), (3) and success at least $`1-\varepsilon`$, gives
$$
 \sum_{s>m\vee m_0} E d_s(x_s,q_s)\le L(1+D')/\sqrt n.               \tag{9}
$$
Here and below the sum stops at $`n`$. The same estimate holds if tapes were fixed to give average success at least $`1-\varepsilon`$. The subscript on $`q_s`$ denotes the law used at remaining time $`s`$.

**Local mass lemma.** Fix $`\gamma\in(0,1)`$ sufficiently close to one. For either sign $`e\in\{1,-1\}`$ and every integer
$`\max(m,m_0,n^\gamma)\le t\le n/2`$,
$$
 \Pr\{1\le e x_t/\sqrt t\le2\}\ \ge\ c\sqrt{t/n}                      \tag{10}
$$
for large $`n`$. The constants are uniform in the timing schedule. In particular this is a statement about actual posterior-based predictions, not a reference code ensemble.

*Proof.* Choose $`0<\zeta<1`$ and then $`\gamma`$ so that $`\gamma>1/2`$ and $`\gamma(1-\zeta)\lambda>1`$. Take a smooth nonnegative bump $`\psi`$ bounded by one, positive on a subinterval and supported on $`[1,2]`$ for $`e=1`$ or $`[-2,-1]`$ for $`e=-1`$. For $`s\ge t`$ use
$$
 P(s,x)=t^{-1/2}E\,\psi\big((x+\sqrt{s-t}\,Z)/\sqrt t\big)
$$
with $`Z`$ standard normal. This solves the heat equation and for $`0\le j\le4`$,
$$
 |\partial_x^j P(s,x)|\le L_j s^{-(j+1)/2} w(x/\sqrt s),
 \qquad w(z)=e^{-(1-\zeta)z^2/2}.                                    \tag{11}
$$
For $`s\ge2t`$ differentiate the Gaussian kernel and use $`|y|\le2\sqrt t`$ on the support of the terminal test, absorbing fixed polynomial factors in the exponential slack. For $`s\le2t`$ differentiate the bump and use the Gaussian probability of hitting its support, directly at $`s=t`$. Time derivatives follow from the equation.

Recall $`E_q \xi_q=-(D(q\Vert Q)+b)/\sigma`$, $`D(q\Vert Q)\le\|\delta\|^2`$, and $`|E_q\xi_q^2-1|\le L\|\delta\|`$ by [P, (8)] and $`b\le L\|\delta\|`$. Taylor expansion and (11) therefore give the absolute one-step error
$$
 |E_q P(s-1,x+\xi_q)-P(s,x)|
 \le L s^{-1} w(z)(\|\delta\|^2+b)+L s^{-2}.                        \tag{12}
$$
Indeed the second moment change costs $`L s^{-3/2} w(z)\|\delta\|`$, absorbed by Young's inequality; use the global third derivative bound and the uniform third absolute moment for the remainder. Time replacement terms are $`O(s^{-2})`$ by the heat equation.

Inside the window of (4) bound $`\|\delta\|^2+b`$ by $`L(\|\delta-\delta_*\|^2+b)+L\log s/s`$. The term with $`\delta_*`$ thus costs at most $`L(1+\log t)/t`$ in total. For the rest use $`w(z)/\varphi(z)\le L s^{\zeta\lambda/2}`$ in the window. Take $`\zeta`$ also small enough that $`\zeta\lambda<1`$. By (9) the resulting expected total is at most
$$
 L t^{-(1-\zeta\lambda)/2}(1+D')/\sqrt n=o(n^{-1/2}).
$$
Outside the window use boundedness of $`\delta,b`$ and sum $`L s^{-1-(1-\zeta)\lambda/2}`$, again $`o(n^{-1/2})`$. The remaining $`O(1/t)`$ terms and the previous logarithmic term are negligible as well. Thus
$`E P(t,x_t)=P(n,x_n)+o(n^{-1/2})`$.
For $`t\le n/2`$ the initial Gaussian convolution is at least $`c/\sqrt n`$ by compactness of $`x_n/\sqrt n`$ and positivity of the bump on a subinterval. This proves (10).

### 4. A silent interval cannot track the optimal slope

Choose a sign $`e`$ for which
$$
 \beta=\|\Pi_K(-e A^2)\|^2/(2\sigma)>0.
$$
This exists by $`\Delta>0`$. On the chosen side, the projection identity on a cone gives
$$
 \langle\delta_*(s,x),A^2\rangle=-\beta x/s\qquad(e x>0).              \tag{13}
$$
The obstruction below compares (13) with what the encoder can actually do in the absence of **new** observations.

**Silent-interval lemma.** Suppose a block of $`h`$ consecutive forward uses starts at remaining time $`s`$, with $`s-h\ge m\vee m_0`$. Assume that given the output prefix up to this start and the true message, the entire sequence of $`h`$ inputs is fixed. For all sufficiently large $`s`$ and $`2\le h\le\kappa s`$, with a sufficiently small channel-dependent constant $`\kappa>0`$, conditional on any reached prefix with $`1\le e x_s/\sqrt s\le2`$ we have
$$
 E\left[\sum_{j=0}^{h-1} d_{s-j}(x_{s-j},q_{s-j})\ \bigg|
                   \text{starting prefix}\right]
     \ \ge\ \frac{c}{\sqrt s}\frac{h^2}{s^2}.                         \tag{14}
$$

*Proof.* All probabilities and expectations here condition on the starting prefix. Use **forward** indices $`i=1,\ldots,h`$ within this block, write $`\mathcal F_j`$ for the outputs through its $`j`$th step, and let $`I_i`$ be the prescribed input row at $`i`$, a function of the true message. Given that message the output letters are independent, with respective laws $`W_{I_i}`$. Reindex the predictions as $`q_i=\mathcal L(Y_i\mid\mathcal F_{i-1})`$, $`\delta_i=q_i/Q-1`$, $`b_i=-q_i A`$. The raw score and the log likelihood adjustment are
$$
 a_i=A(Y_i)/\sigma,\quad S_j=\sum_{i=1}^j a_i,\quad
 L_j=\sum_{i=1}^j\log(q_i(Y_i)/Q(Y_i)),\quad
 x_{s-j}=x+S_j-L_j/\sigma,
$$
where $`x=x_s`$ and empty sums vanish. Unlike $`a_i`$, the adjusted increments need not be independent given the message.

Take $`0<r<1/16`$, to be chosen small, followed by $`\kappa`$ small depending on $`r`$. Stop at the first $`j\ge1`$ with
$$
 |S_j|\ge 2r\sqrt s\qquad\text{or}\qquad |L_j|\ge(\sigma/4)\sqrt s,
$$
or at $`h`$ if earlier, calling the stopped index $`\tau`$. For $`j<\tau`$, $`x_{s-j}/\sqrt{s-j}`$ stays on the chosen side in a fixed compact set away from zero. Write
$$
 \mathcal E=E\sum_{i=1}^h 1_{\{\tau\ge i\}}
   \left(\|\delta_i-\delta_*(s-i+1,x_{s-i+1})\|^2+b_i\right).
$$
By (4) the left of (14) is at least $`c\mathcal E/\sqrt s`$. It suffices to work under
$`\mathcal E\le h^2/s^2`$,
since the reverse inequality already proves the claim. In what follows the unspecified constants in the estimates are independent of $`r,\kappa`$ for small $`r,\kappa`$, with explicit dependence on $`r`$ shown where needed.

**Stopping estimates.** The target is $`O(s^{-1/2})`$ before stopping, so
$$
 E\sum_{i=1}^h1_{\{\tau\ge i\}}(\|\delta_i\|^2+b_i)\le L h/s.
$$
Consequently $`E L_{\tau\wedge j}\le L h/s`$ by conditional relative entropy. Also $`e^{-L_j}`$ is a nonnegative supermartingale, allowing zero predictive probabilities. The function $`u+e^{-u}-1`$ is bounded below by a positive constant times $`\min(u^2,|u|)`$ on the real line. Applying this at $`\tau\wedge j`$ gives
$$
 E|L_{\tau\wedge j}|\le L\sqrt{h/s},\qquad
 \Pr(\mathcal L)\le L h/s^{3/2},\qquad
 \mathcal L=\{|L_\tau|\ge(\sigma/4)\sqrt s\}.                          \tag{15}
$$
For the raw score write
$$
 S_{\tau\wedge j}=M_j-D_j,\qquad
 D_j=\sigma^{-1}\sum_{i\le j}1_{\{\tau\ge i\}} b_i .
$$
Here $`M_j`$ is a bounded-increment martingale with $`M_0=0`$. We have $`E D_h\le L\mathcal E`$, $`E D_h^2\le L h\mathcal E`$ by $`D_h\le Lh`$, and $`E\max_{j\le h}|M_j|^p\le L_p h^{p/2}`$ for $`p=2,4`$ by the bounded-increment maximal inequality. It follows that
$$
 \Pr(\mathcal R)\le L h/(r^2 s),\qquad
 \mathcal R=\{\max_{\ell\le\tau}|S_\ell|>r\sqrt s/2\}.                 \tag{16}
$$

**A leave-one-letter test.** Fix $`\lceil h/2\rceil\le j\le h-1`$. Let $`\chi:[0,\infty)\to[0,1]`$ equal one through $`1/2`$, zero from $`1`$ on, and be linear in between. Define
$$
 \begin{aligned}
 \chi_j&=\chi\left(\frac{\max_{\ell\le j}|S_\ell|}{r\sqrt s}\right),\\
 \chi_{j,i}&=\chi\left(\frac{\max_{\ell\le j}
                       |S_\ell-1_{\{\ell\ge i\}}a_i|}{r\sqrt s}\right),\\
 T_j&=\sum_{i=1}^j a_i 1_{\{\tau\ge i\}}\chi_{j,i}.
 \end{aligned}                                                       \tag{17}
$$
This test is observable at step $`j`$. Given the true message, the weight $`1_{\{\tau\ge i\}}\chi_{j,i}`$ does not use letter $`i`$: the stopping indicator is predictable and the other factor deletes the letter from every affected raw sum. This is why it is important to truncate the **raw** path here, not the adjusted path. For any bounded function $`u`$ of the message with $`|u|\le1`$,
$$
 |E[T_j u]|
 \le \sigma^{-1}\sum_{i\le j} E[1_{\{\tau\ge i\}}(-W_{I_i} A)]
 \le L\mathcal E.                                                     \tag{18}
$$
Indeed conditional independence replaces $`a_i`$ by $`W_{I_i} A/\sigma\le0`$. Drop $`\chi_{j,i}`$ after taking absolute values, and use predictability to average the row deficit into $`b_i`$. In particular (18) applies up to a fixed multiplier to $`u=W_{I_{j+1}} A^2-V`$, whose conditional expectation given $`\mathcal F_j`$ is $`q_{j+1} A^2-V`$.

We record quantitative properties of the test. Lipschitz continuity and bounded letters give
$$
 |T_j-\chi_j S_{\tau\wedge j}|\le L h/(r\sqrt s),\qquad
 |T_j|\le 2r\sqrt s,\qquad E T_j^2\le L h.                             \tag{19}
$$
The second and third assertions follow from the first and $`\kappa`$ sufficiently small compared with $`r^2`$, using the stopped moment bounds. Also $`T_j\ne0`$ implies $`\max_{\ell\le j}|S_\ell|\le r\sqrt s+\max|a_i|<2r\sqrt s`$ for large $`s`$. Thus on $`\{\tau\le j\}`$ the test can be nonzero only on $`\mathcal L`$.

Most importantly,
$$
 E[1_{\{\tau>j\}} T_j S_j]\ge c_0 h                                 \tag{20}
$$
with $`c_0>0`$ independent of sufficiently small $`r`$ once $`\kappa`$ is taken small enough depending on $`r`$. To check this, the conditional variances of the martingale differences give
$$
 E M_j^2=
 \sum_{i\le j} E\left[1_{\{\tau\ge i\}}
          (q_i A^2-b_i^2)/\sigma^2\right]
 \ge j(1-\Pr(\mathcal L\cup\mathcal R))
           -L\sqrt{j h/s}-L\mathcal E.
$$
Here $`|q_i A^2-V|\le L\|\delta_i\|`$ and we used Cauchy–Schwarz. For $`j<h`$ any stop through $`j`$ belongs to $`\mathcal L\cup\mathcal R`$. Equations (15)–(16) make this lower bound at least $`j/2`$ for small $`\kappa/r^2`$ and large $`s`$. Removing $`\mathcal L\cup\mathcal R`$ costs at most $`L h\sqrt{\Pr(\mathcal L\cup\mathcal R)}`$ by the fourth moment bound. On its complement $`\tau>j`$, $`\chi_j=1`$, and $`S_j^2\ge M_j^2/2-D_j^2`$. As $`E D_j^2\le L h\kappa^2`$, this proves a lower bound $`c h`$ for $`E[1_{\{\tau>j\}}\chi_j S_j^2]`$. Replacing $`\chi_j S_j`$ there by $`T_j`$ costs at most $`L h\sqrt\kappa/r`$ by (19) and the stopped second moment. This proves (20).

**The mismatch.** By (18) with the future variance and with the constant function,
$$
 \left|E\left[T_j\left(q_{j+1} A^2-V+\frac{\beta x}{s-j}\right)\right]\right|
 \le L\mathcal E .
$$
Restricting the expectation to $`\tau>j`$ costs at most $`L r h/s`$, by (15), (19) and the support property. On this event, by (13), the parenthesis is exactly
$$
 \langle\delta_{j+1}-\delta_*(s-j,x_{s-j}),A^2\rangle
        -\frac{\beta S_j}{s-j}+\frac{\beta L_j}{\sigma(s-j)} .
$$
The last term times the test costs at most $`L r\sqrt h/s\le L r h/s`$ in expectation by (15) and (19). Using (20) and Cauchy–Schwarz on the remaining error gives
$$
 c_0\beta\, h/s\le
 L\sqrt h\,\big(E[1_{\{\tau>j\}}\|\delta_{j+1}-\delta_*(s-j,x_{s-j})\|^2]\big)^{1/2}
       +L\mathcal E+L r h/s .
$$
First take $`r`$ small enough, then $`\kappa`$ small enough for the preceding arguments and to absorb $`L\mathcal E\le L\kappa h/s`$. The expectation inside the square root is at least $`c h/s^2`$. There are $`\lfloor h/2\rfloor`$ such $`j`$; summing gives $`\mathcal E\ge c h^2/s^2`$. This proves (14).

### 5. Counting the silent intervals

Take the integer range of remaining times from $`\lfloor n/2\rfloor`$ down to
$`t_*=\max(m,m_0,\lceil n^\gamma\rceil)`$, ignoring the claim when this leaves no range, since then $`H`$ is bounded. Partition the corresponding forward uses at every opportunity for the encoder to **receive** a new packet. Inside each resulting block the inputs are fixed given the message and output prefix at the start. Subdivide further by a deterministic geometric grid, so each resulting piece of length $`h`$ starting at $`s`$ has $`h\le\kappa s`$. This takes at most $`L(1+H)`$ extra cuts: for example march down by $`\lfloor\kappa s/2\rfloor`$ uses at a time, truncating at $`t_*`$, and overlay the packet cuts. Therefore the total number $`N`$ of pieces is at most $`B+L(1+H)`$.

Write $`T=\log(\lfloor n/2\rfloor/t_*)`$. We have
$`T\ge(1-\gamma)H-L`$:
if the cutoff is the lag use $`\log(n/m)`$, and otherwise use $`(1-\gamma)\log n`$ up to bounded rounding. For each piece,
$`\log(s/(s-h))\le L h/s`$.
Pieces of length one have total $`h/s`$ at most $`N/t_*`$. If $`B\ge H^2`$ the lower bound of (1) is already trivial after adjusting constants. Otherwise $`N/t_*\to0`$ uniformly, since $`H\le\log(n+1)`$. Hence for sufficiently large $`H`$,
$$
 \sum_{h\ge2} h/s\ge c H,\qquad
 \sum_{h\ge2} h^2/s^2 \ge c H^2/(1+H+B).                             \tag{21}
$$
The latter follows by Cauchy–Schwarz. For each such piece, apply (10) at its starting time and then (14), using nonnegativity outside the selected range of scores. Its contribution to (9) is at least $`c h^2/(s^2\sqrt n)`$. Summing over the disjoint pieces proves the lower bound in (1). This argument allows any number of bits per packet.

### 6. A reset tracker with an arbitrary budget

We now give the matching upper bound on loss using only one bit at a time. We rely on the approximation, local mass and deterministic conversion estimates in [L, §§3–4, 6]. We include the details of the changed timing, since simply thinning the single long tracker there need not give the required uniform error bound.

For $`m<m_0`$ voluntarily increase the lag to $`m_0`$ as in [L]. This changes $`H`$ by a bounded amount and cannot increase $`H^2/(1+H+B)`$. Bounded $`H`$, including $`m\ge n/16`$, is covered by [P] without feedback. Assume $`m_0\le m\le n/16`$ with $`m_0`$ large enough throughout. Fix a resolution parameter $`1\le J\le 1+H`$. We will use at most
$$
 L_1 J(1+H)\quad\text{bits, and lose at most}\quad
 L_2(1+H/J)\quad\text{in log size}.                                   \tag{22}
$$

In this direction the score uses the prescribed predictive laws, not posterior fractions, and starts at $`x_n=(nC-R)/\sigma`$ without a shift. For remaining time $`t>m`$, set $`z_t=x_t/\sqrt t`$ and use
$$
 q/Q-1=\Pi_K(-v_t A^2)/(2\sigma\sqrt t),\qquad
 |v_t|\le L_3\sqrt{\log(2+t)}.                                       \tag{23}
$$
This is an active mixture if $`m_0`$ is large. For zero direction always use the same maximizing input law $`P^*`$. At the last $`m`$ uses take $`q=Q`$. The score updates by the increments of §2 with conditional output law $`q`$. The receiver knows the control exactly from its own observations and the rules. By [L, (13), (14)], with $`F`$ of [L, §3],
$$
 \begin{split}
 E_q F(t-1,x_t+\xi_q)-F(t,x_t)
   &\ge -L t^{-2}(1+\log t)^p P_0(z_t)
         -L t^{-3/2}\varphi(z_t)(z_t-v_t)^2,\\
 E P_0(z_t)&\le L\sqrt{t/n}.
 \end{split}\tag{24}
$$
Also for any $`h\ge1`$ consecutive prefix uses whose remaining times are within a factor two, with initial remaining time $`s`$ and score change $`D_h`$, [L, (19)] gives
$$
 E[e^{|D_h|/\sqrt h}\mid\text{starting observations}]\le L .
                                                                         \tag{25}
$$
We will also use $`\Pr\{|D_h|>u\sqrt s\mid\text{starting observations}\}\le L e^{-c u^2}`$ for $`u\ge0`$. Indeed (23) gives bounded increments and conditional drift at most $`L\log(2+t)/t`$, so the accumulated drift is at most $`L\sqrt h`$, and the martingale part obeys Azuma's inequality. Bounds (24)–(25) depend only on the channel and the clipping constant, not on the resolution.

Take $`a=\lfloor n/4\rfloor`$ and $`v_t=0`$ on the first $`a`$ slots. Reserve the same early label as in [L, §6]: independently label each length-$`\lfloor n/8\rfloor`$ output word uniformly among $`2^{\lceil2\log_2(n/m)\rceil}`$ choices, sending its bits in successive slots as there. It is received before use $`a+1`$ and is ignored by the control. The label table is fixed in the deterministic conversion. The contribution of the first $`a`$ uses to the sum of the second error in (24) is $`O(1/\sqrt n)`$ by boundedness of $`z^2\varphi(z)`$.

**Epochs.** Split the remaining prefix into epochs from remaining time $`s`$ down to $`e=\max(m,\lceil s/2\rceil)`$, then iterate with $`s=e`$ until reaching $`m`$, starting at $`n-a`$. During this epoch the uses correspond to $`s\ge t>e`$. Set
$$
 J_s=\min(J,s),\quad h=\lceil s/J_s\rceil,\quad
 R_s=L_4\sqrt{\log(2+J_s)},\quad
 u=\left\lceil\log_2(2\lceil R_s\sqrt{J_s}\rceil+1)\right\rceil .
$$
Here $`L_4`$ is a large fixed constant; choose $`L_3`$ in (23) accordingly, since $`s\le2t`$ in the epoch. The following schedule is deterministic.

* At epoch start the receiver rounds $`x_s`$ to the nearest multiple of $`\sqrt{s/J_s}`$ with integer multiplier between $`-\lceil R_s\sqrt{J_s}\rceil`$ and $`\lceil R_s\sqrt{J_s}\rceil`$. Call this estimate $`Y_0`$. Send its index in the first $`u`$ slots of the epoch, setting $`v_t=0`$ until all its bits have arrived. If $`s-e\le u+m`$, omit all transmissions and use $`v_t=0`$ for this epoch.
* After those first $`u`$ slots, sample at intervals of $`h`$ further slots. At the $`k`$th such time, $`k\ge1`$, with score $`X_k=x_{s-u-kh}`$, send the sign of $`X_k-Y_{k-1}`$, counting zero as positive. Update
$$
 Y_k=Y_{k-1}+b\,\operatorname{sign}(X_k-Y_{k-1}),\qquad b=B_*\sqrt h .
$$
  Retain only samples whose bit can be used during this epoch. As each bit arrives the sender forms the same update. After receiving the index take $`v_t`$ to be $`Y_j/\sqrt t`$ clipped to $`[-R_s,R_s]`$, where $`j`$ is the latest received sign index, or zero if none. At each new epoch discard the old estimates.

Each epoch uses at most $`u+J_s`$ bits, and there are at most $`L(1+H)`$ epochs. Since $`u=O(\log(2+J_s))`$, the total, including the early label, satisfies the budget in (22). Unlike a reset using a full precise score, this sends no index with a number of bits growing like $`\log s`$ when $`J`$ is small.

**Tracking estimate.** We show that the contribution per epoch is at most
$$
 \sum_{s\ge t>e} t^{-3/2} E[\varphi(z_t)(z_t-v_t)^2]
 \ \le\ \frac{L}{\sqrt n}\left(\frac1{J_s}+\frac{m+u}{s}\right).        \tag{26}
$$
The initial wait, including a fully omitted epoch, costs at most $`L(m+u)/(s\sqrt n)`$ by $`z^2\varphi(z)\le L P_0(z)`$ and (24).

For later times the reset estimate satisfies
$$
 E[\varphi(z_t)|x_s-Y_0|^2]\le L (s/J_s)\sqrt{s/n}.                   \tag{27}
$$
On $`|x_s|\le R_s\sqrt s`$ the squared rounding error is at most $`s/J_s`$, so use (24). Outside, the conditional expectation of $`\varphi(z_t)`$ given the epoch start is at most $`L e^{-c z_s^2}`$: either $`|x_t|\ge |x_s|/2`$ or the conditional deviation bound after (25) applies. The squared rounding error is at most $`L s(1+z_s^2)`$ there. Choose $`L_4`$ so that $`(1+z_s^2)e^{-c z_s^2}\le L P_0(z_s)/J_s`$ for $`|z_s|>R_s`$. The exponential rate $`c`$ here can be fixed independently of $`L_4`$: take $`m_0`$ sufficiently large after $`L_4`$ so that the increments are bounded by a channel-only constant and the drift on a scale $`s`$ is at most $`\sqrt s`$ (the bound is $`O(L_4^2\log(2+s))`$). This justifies the choice without circularity. Apply (24) at $`s`$ to finish (27).

For times $`v\ge t`$ within this epoch the elementary localization
$$
 \varphi(z_t)\le L P_0(x_v/\sqrt v)
                  (1+|x_t-x_v|/\sqrt t)^4
$$
and conditional moments from (25) imply
$$
 E[\varphi(z_t)|x_v-x_w|^2]\le L(v-w)\sqrt{s/n}
 \qquad (s\ge v\ge w\ge t).                                        \tag{28}
$$
Use Cauchy–Schwarz conditional on the history at $`v`$ and then (24); the zero-length case is immediate. In particular with $`X_0=x_{s-u}`$ the initial change from $`x_s`$ to $`X_0`$ costs $`L u\sqrt{s/n}`$, and the change from $`X_j`$ to $`x_t`$ costs at most $`L(m+h)\sqrt{s/n}`$ since the latest received sample is at most $`m+h`$ uses old. This includes $`j=0`$ after index receipt.

The elementary recursion of [L, (18)] now gives
$$
 |X_j-Y_j|\le |X_0-Y_0|+
 \max_{0\le k\le j}
 \left(b+\sum_{\ell=k+1}^j(|X_\ell-X_{\ell-1}|-b)\right)_+ .
$$
Conditionally on the history at sample $`k`$ (at $`s-u`$ for $`k=0`$), the fourth moment of the positive part indexed by $`k`$ is at most $`L h^2 e^{-c(j-k)}`$: use (25) at parameter $`1/\sqrt h`$, choose $`B_*>\log L+1`$ for its constant, and iterate. Multiplying the squared positive part by $`\varphi(z_t)`$ costs at most $`L h e^{-c(j-k)/2}\sqrt{s/n}`$ in expectation by the same conditional localization as in (28). Sum over $`k`$ to bound the squared maximum. With (27)–(28) this gives
$$
 E[\varphi(z_t)|x_t-Y_j|^2]\le L(h+m+u)\sqrt{s/n}.
$$
Finally clipping adds at most $`(|z_t|-R_s)_+`$ to the normalized error before squaring. Enlarge $`L_4`$ if necessary to have $`\varphi(z)z^2 1_{\{|z|>R_s\}}\le L P_0(z)/J_s`$. This and $`h\le 2s/J_s`$ prove (26).

The sum of $`1/J_s`$ over epochs is at most $`L((1+H)/J+1)`$ because $`1/J_s\le1/J+1/s`$. Likewise $`\sum_s(m+u)/s\le L`$ over epoch starts, by geometric spacing, $`s\ge m`$, and $`u\le L\log(2+s)`$. For example, apart from a possible truncated last interval, $`s`$ decreases by at least a fixed factor in each step for $`m_0`$ large, so each dyadic band contains at most a constant number of starts. Thus
$$
 \sum_{t=m+1}^n t^{-3/2}E[\varphi(z_t)(z_t-v_t)^2]
 \ \le\ L(1+H/J)/\sqrt n .                                          \tag{29}
$$

**Maximal error.** The first error of (24) sums in expectation to $`O(1/\sqrt n)`$ by the same local mass bound. The iid $`Q`$ suffix comparison and interference estimate [L, (4), (24)] therefore give hard-test success at least $`F(n,x_n)-L(1+H/J)/\sqrt n`$, with expected interference charge still $`O(1/\sqrt n)`$ (only the local mass at $`m`$ enters that charge). Apply exactly the own-tree conversion [L, §6], treating all received indices and signs as the received transcript. Namely use the iid maximizing initial word; afterwards draw independent rows by message, slot, early label and received control transcript with the prescribed mixture, and an independent maximizing iid suffix word per label and message. The control ignores the early label. The row replacement bound [L, (26)] is unchanged since $`|v_t|\le L_4\sqrt{\log(2+J)}`$. Its squared martingale bound and the suffix contribution are still $`O(1/n)`$ by [L, (27)], since $`J\le 1+H`$ and the number of early labels is at least $`(n/m)^2`$. The total expected nonnegative loss in [L, (25)] is now $`O((1+H/J)/\sqrt n)`$ by (29). Fix the table and trees, retain at least half the messages by their combined losses, and leave the control parameters unchanged. This gives a deterministic code with minimum message success at least $`F(n,x_n)-L(1+H/J)/\sqrt n`$ at the retained size. Inverting as in [L, §6] costs $`O(1+H/J)`$ in log size, because $`1+H/J=O(1+\log n)`$ and the error interval is compact. This proves (22).

If $`B<2L_1(1+H)`$, take no feedback: loss $`O(1+H)`$ suffices in (1). Otherwise take $`J=\min(1+H,\lfloor B/(L_1(1+H))\rfloor)`$ in (22), enlarging $`L_1`$ to cover rounding. Then $`1+H/J\le L(1+H^2/(1+H+B))`$. This proves (1). $`\square`$

What remains open in this argument is the sharp constant in the diverging loss regime, and whether one-bit and unrestricted packets have the same constant there. The lower bound uses the lack of an update over an interval, not a quantitative limit on the precision of the next update.
