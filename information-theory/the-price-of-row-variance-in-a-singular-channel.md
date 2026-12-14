# The price of row variance in a singular channel
## A projection on a cone gives a polynomial feedback gain, with bounded logarithmic remainder

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. No result from another draft is needed.*

> **导读**　一个收到的字母一旦与几条消息相容，似然就完全相同。这样的信道叫奇异信道。反馈让发送方知道还有多少条消息活着，因而能在接下来的每一步微调它们的分组，改变得分的方差。改变太多会损失容量。两者平衡后，收益可精确到一个常数因子。哪怕所有达容量分布实际用到的行都有相同方差，只要有一行达到容量半径却从不被使用，其方差不同，就可能获得这个收益。另一个例子把容量固定在每次传输 $`\log 3`$ 纳特，而消息数之比的多项式次数没有统一上界。

### 1. Statement

Let $`W`$ be a fixed finite discrete memoryless channel, without cost constraint. Discard impossible outputs. Suppose the channel is **singular**: in each output column $`y`$, all positive entries equal a single number $`w_y`$. This assumption covers the entire table, not only the rows used at capacity. Logs are natural.

Use exactly $`n`$ channel uses to send a uniform message from $`M`$ choices. With feedback the encoder knows the earlier outputs before the next use; without feedback it knows only the message. A decoder lists at most $`d`$ messages. For an integer $`d\ge1`$ and error tolerance $`0<\varepsilon<1`$ write $`M_{\rm f}^*`$ and $`M_{\rm o}^*`$ for the largest sizes with and without feedback, respectively. Either average or maximal error may be used, where an error means failing to list the true message. Achievability uses deterministic codes. The converses also hold with independent random tapes, by fixing the tapes for the average-error bound.

Denote the capacity by $`C`$ and the capacity-achieving output distribution by $`Q`$. Put
$$
 g(y)=\log(w_y/Q_y),\qquad A=g-C,\qquad V=Q A^2,\qquad \sigma=\sqrt V .
$$
For a row $`W_i`$ let $`d_i=C-W_i g`$. Then $`d_i\ge 0`$. Call rows with $`d_i=0`$ active. Work in $`L^2(Q)`$ with its usual real inner product and norm, and define
$$
 K=\operatorname{cone}\{ W_i/Q-1 : d_i=0 \},
 \qquad
 \boxed{\displaystyle
  \Delta=\frac{\|\Pi_K(A^2)\|^2+\|\Pi_K(-A^2)\|^2}{16 V}.}             \tag{1}
$$
Division and squaring are componentwise. The cone uses nonnegative linear combinations and $`\Pi_K`$ is metric projection. Do not replace the cone by a linear span if some active rows are unavailable.

**Theorem.** If $`V>0`$, then
$$
 \begin{aligned}
 \log(M_{\rm o}^*/d)&=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+O(1),\\
 \log(M_{\rm f}^*/d)&=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
                                     +\Delta\log n+O(1).             \tag{2}
 \end{aligned}
$$
Here $`\Phi`$ and $`\varphi`$ denote the standard normal distribution function and density. The bounds are uniform in $`d`$ and in $`\varepsilon`$ on any compact subinterval of $`(0,1)`$. Constants depend on that interval and on the **fixed channel**. No nonlattice assumption is made. In particular the ratio of message counts is $`\Theta(n^\Delta)`$; it is bounded if and only if **every active row** has information variance $`V`$.

For clarity, the maximizing output is unique by strict concavity of output entropy, and has full support since mixing in a row reaching a missing letter gives an entropy gain of order $`s\log(1/s)`$ against a linear cost. The one-sided derivatives of mutual information then give $`W_i g\le C`$ and equality on every row in the support of any maximizer. Equivalently,
$$
 I(P,W)=C-\sum_i P_i d_i-D(PW\Vert Q).
$$
Thus all maximizing input laws give the same information variance $`V`$, even though individual row variances can differ. The cone $`K`$ is orthogonal to $`1`$ and $`A`$. Both projections in (1) vanish exactly when $`A^2`$ is orthogonal to all its generators; on an active row $`W_i A^2`$ is the row variance. If $`V>0`$ then $`C>0`$, since at zero capacity all rows coincide.

**Scope and context.** [Wagner, Shende and Altuğ, Theorem 3](https://arxiv.org/pdf/1908.11428#page=6) rule out a second-order feedback gain at positive simple dispersion. [Altuğ and Wagner](https://arxiv.org/pdf/1908.11419) treat the symmetric singular case including feedback, and discuss the asymmetric constant-composition restriction in §IV.B (see also [their earlier paper](https://arxiv.org/pdf/1309.5126)). Both examples below are asymmetric. The no-feedback part of (2) is also a case of [Three logarithmic terms in the normal approximation for channel coding](three-logarithmic-terms-in-the-normal-approximation-for-channel-coding.md). The all-row equal-moment case here agrees with [No logarithmic feedback gain on a singular capacity face](no-logarithmic-feedback-gain-on-a-singular-capacity-face.md), whose capacity-face condition also allows nonsingular tables. The unequal-variance result in [A third term from unequal row variances](a-third-term-from-unequal-row-variances.md) assumes nonsingularity and a full-support maximizer. Below we give direct arguments for both lines of (2).

### 2. Two examples

**Unbounded powers at fixed capacity.** For a fixed integer $`k\ge2`$, use one deterministic input with its own output, in disjoint union with a $`2^k`$-ary erasure channel revealing its input with probability $`1/k`$. The maximizing distribution gives mass $`1/3`$ to the deterministic input and spreads $`2/3`$ uniformly over the other inputs. Indeed $`C=\log 3`$, by checking all row divergences to the resulting output law. The maximizing law is unique since the revealed labels determine its coordinates. Write $`\ell=\log 2`$ and $`v=(k-1)\ell^2`$. The deterministic row has $`A=0`$ and each other row has $`A=(k-1)\ell`$ on a reveal and $`A=-\ell`$ on erasure. Thus $`V=2v/3`$.

Since $`Q`$ comes from a full-support maximizing law, $`K`$ is a subspace: the generators have a strictly positive relation summing to zero. The projection of $`A^2`$ is $`v\,1_{\rm erasure\ component}-V`$, where the component includes both its revealed labels and its erasure output. This belongs to the subspace by changing the mass of the two components and leaves a residual of identical expectation on each row. Consequently
$$
 \Delta=\frac{(2/9)v^2}{8(2v/3)}
        =\frac{(k-1)(\log 2)^2}{24}.
$$
For $`k=51`$ the power exceeds one. This is an asymptotic comparison for each fixed alphabet, not a practical small-blocklength claim or an estimate uniform in $`k`$.

**A gain from one unavailable row.** Take three disjoint sets of output labels of sizes $`2,4,8`$. Each of the $`64`$ base inputs selects one label from each set, assigning probabilities $`1/4,1/2,1/4`$ in that order. Add one row assigning $`1/4`$ to each of the two labels in the first set and two specified labels in the last set. Uniform base inputs yield $`Q`$, uniform within each set with respective masses $`1/4,1/2,1/4`$. Here $`g`$ has values $`\ell,2\ell,3\ell`$. Every row meets the radius $`C=2\ell`$, but the added row never occurs at capacity: it puts no mass on the middle set. All usable rows have variance $`V=\ell^2/2`$; the added one has variance $`\ell^2`$.

The base cone is the space of functions of zero mean on each set, by varying one selected label at a time and using the positive base relation. Modulo this space, the added generator is $`H=(1,-1,1)`$ on the three sets. Thus $`K`$ is that space plus the ray through $`H`$. As $`A^2=V(1+H)`$, the positive projection has squared norm $`V^2`$ and the negative projection vanishes. The extra exponent is $`(\log 2)^2/32`$ instead of zero. The channel remains singular, and even the full law of the information under every maximizing input is unchanged by the extra row.

### 3. Posterior counts and a controlled score

For a fixed deterministic feedback code, a message is compatible with a prefix if all its prescribed transitions along the prefix are positive. Each compatible message gives that prefix exactly the same likelihood, the product of the $`w_y`$ along it. The posterior is uniform on the survivors. At any reached prefix let $`P`$ be the fractions of survivors assigned to the different next inputs and put $`q=PW`$. The next output has law $`q`$. The survivor count is multiplied by $`q_y/w_y`$ on output $`y`$.

Accordingly allow a controller to choose **any** $`q`$ in the row hull at each prefix. Define the score and its standardized increment by
$$
 J_q(y)=\log(w_y/q_y),\qquad
 \xi_q(y)=\frac{J_q(y)-C}{\sigma}\quad(q_y>0).
$$
Write $`R=\log(M/d)`$ and start at $`x_0=(nC-R)/\sigma`$. With $`x`$ updated by $`\xi_q`$ at each step, $`x_n=(\sum J_q-R)/\sigma`$. For the actual fractions the conditional list success at the end is at most
$$
 U(x_n)=\min(1,e^{\sigma x_n}).
$$
This gives a converse by allowing arbitrary policies without integer constraints.

For the reverse direction choose a prefix policy $`q`$ not depending on the message and a representing input mixture $`P`$ at each prefix. Draw independently for every message and every prefix its input from this mixture. In this random tree experiment the true output has precisely the controlled law. Conditional on a true path, a different random tree is compatible with probability $`\prod(q_y/w_y)=\exp(-\sum J_q)`$. If the list takes up to $`d`$ compatible messages, error requires at least $`d`$ other compatible messages. Hence conditional mean success, averaging over the other trees, is at least
$$
 L(x_n)=(1-e^{-\sigma x_n})_+ .                                      \tag{3}
$$
We shall also pass to deterministic maximal-error codes, not merely to averages over trees.

The next two sections prove upper and lower bounds for these terminal payoffs. Time $`t`$ counts remaining steps plus a fixed buffer. We build functions $`F_+,F_-`$ such that for all sufficiently large integer $`t`$,
$$
 \begin{array}{ll}
 E_q F_+(t-1,x+\xi_q)\le F_+(t,x)
      &\text{for all }q\text{ if }F_+(t,x)<1,\\
 E_q F_-(t-1,x+\xi_q)\ge F_-(t,x)
      &\text{for one specified }q=q(t,x)\text{ at each }x .
 \end{array}                                                         \tag{4}
$$
The lower policy will use only active rows and stay uniformly close to $`Q`$.

### 4. The time-dependent correction

Let $`z=x/\sqrt t`$ and put
$$
 \mu_3=Q(A/\sigma)^3,\qquad
 a(z)=\frac{\|\Pi_K(-z A^2)\|^2}{8\sigma^3},\qquad
 \alpha=\int a(z)\varphi(z)\,dz=\frac{\Delta}{\sigma},\qquad
 f(z)=a(z)+\frac{\mu_3}{6}(z^2-1).                                   \tag{5}
$$
The integral identity follows by integrating $`z^2`$ on the two half-lines and using homogeneity for positive scalars. Let $`h(0)=0`$ and
$$
 h'(z)=2 e^{z^2/2}\int_z^\infty (f(s)-\alpha)e^{-s^2/2}\,ds,
 \qquad \frac{z h'(z)-h''(z)}2=f(z)-\alpha .
$$
The integrand has zero full integral so the opposite tail may be used on the left. The function $`f`$ is continuously differentiable and quadratic on each half-line. Gaussian tail integration gives $`h'=O(1+|z|)`$ and $`h=O(1+z^2)`$. The differential equation shows $`h`$ has three continuous derivatives with locally Lipschitz third derivative and polynomial bounds through the fourth derivative off zero.

Define
$$
 F(t,x)=\Phi(z)+t^{-1/2}\varphi(z)(\alpha\log t+h(z)).
$$
For the heat operator $`\mathcal H=\partial_t-\tfrac12\partial_{xx}`$, direct differentiation gives
$$
 \mathcal H F(t,x)=t^{-3/2}\varphi(z) f(z).
$$
We need a little strict slack at every $`x`$, not merely on bounded $`z`$ intervals. Fix $`b=5/8`$, $`B(z)=(1+z^2)^{-2}`$ and
$$
 \Psi(z)=B(z)-D_0\varphi(z),\qquad
 F_\pm(t,x)=F(t,x)\pm t^{-b}\Psi(z).
$$
Choose a fixed $`D_0>0`$ large enough that
$$
 \mathcal H(t^{-b}\Psi(z))\ \ge\ c\, t^{-1-b}B(z),                 \tag{6}
$$
for some $`c>0`$. Indeed the operator on the profile is $`-b\Psi-z\Psi'/2-\Psi''/2`$. For $`B`$ its ratio to $`B`$ tends to $`2-b>0`$ at both ends, and the contribution of $`-D_0\varphi`$ is $`D_0(b-1/2)\varphi`$.

We spell out the uniform error estimates. In estimates only, $`c,c_i,C_i`$ and an unspecified multiplicative constant written $`C'`$ may change from line to line. Constants, including polynomial degrees in $`\log t`$, may depend on the channel. Write $`s_t(z)=t^{-1-b}B(z)`$; little-oh relative to $`s_t`$ below is uniform on the specified set of $`x`$ and controls. For either sign, setting $`H=F_\pm`$, we have
$$
 E_Q H(t-1,x+A/\sigma)-H(t,x)
     =-t^{-3/2}\varphi(z)a(z)
       \mp \mathcal H(t^{-b}\Psi(z))+o(s_t(z)).                    \tag{7}
$$
To see this, expand at fixed $`t-1`$ in space to third order and in time to first order. The centered increment has second moment one; its third derivative term is
$`\mu_3 t^{-3/2}(z^2-1)\varphi(z)/6`$ up to $`o(s_t)`$. This cancels the corresponding part of (5). For all the remainders, the second time derivative, time derivative of the second space derivative, and fourth space derivative are bounded by $`O(t^{-2}(1+\log t)B(z))`$. These bounds follow by the chain rule, since the Gaussian factors multiply polynomials, and for $`B`$ we have $`|B^{(j)}|\le C_j B/(1+|z|)^j`$. The fourth derivative can be used almost everywhere by the Lipschitz property above. The first derivative in space is uniformly $`O(t^{-1/2})`$.

For arbitrary $`q`$, set $`\delta=q/Q-1`$, $`u=\|\delta\|`$, $`d(q)=-qA=\sum P_i d_i`$ and $`J=D(q\Vert Q)+d(q)`$. The mean of $`\xi_q`$ is $`-J/\sigma`$. Uniformly,
$$
 \begin{aligned}
 J&\ge c_1(u^2+d(q)),\\
 E_q\xi_q^2-1&=\sigma^{-2}\big(\langle\delta,A^2\rangle
                                  +2d(q)+O(u^2)\big),\\
 E_q\xi_q^3-\mu_3&=O(u).
 \end{aligned}                                                       \tag{8}
$$
The entropy has expansion $`u^2/2+O(u^3)`$ near zero and is strictly positive away from zero. Expand $`\log(1+\delta)`$ near zero for the other two assertions, using $`\langle\delta,A\rangle=-d(q)`$. Away from zero use compactness and continuity, including $`q_y=0`$ by limits of $`q_y\log^j q_y`$. All absolute moments of any fixed order are uniformly bounded for the same reason.

Let $`H_j=\partial_x^j H(t-1,x)`$ and set
$$
 D_q H=E_q H(t-1,x+\xi_q)-E_QH(t-1,x+A/\sigma).
$$
Taylor expansion and (8) give
$$
 D_q H=-J H_1/\sigma+
   \frac{H_2}{2\sigma^2}\langle\delta,A^2\rangle
   +O\!\left((u^2+d(q))|H_2|+u|H_3|\right)+o(s_t).                \tag{9}
$$
Even when $`q_y`$ is arbitrarily small, the fourth-order error is uniform: $`B((x+\theta \xi_q)/\sqrt{t-1})\le C' B(z)(1+|\xi_q|)^4`$ for $`0\le\theta\le1`$, so the eighth absolute moment suffices.

### 5. Optimizing the one-step inequality

We show that inside the region $`F_+(t,x)<1`$ the right side of (9) is at most $`t^{-3/2}\varphi(z)a(z)+o(s_t)`$ for every $`q`$. For the lower sign our specified $`q`$ gives the opposite inequality everywhere.

**Central region, $`|z|\le\sqrt{\log t}`$.** Write $`L_t`$ for a sufficiently large fixed polynomial in $`1+\log t`$, allowed to change from line to line. Here $`\varphi(z)\ge c t^{-1/2}`$. For $`j=1,2,3`$, differentiating gives
$$
 H_j=t^{-j/2}\left(\Phi^{(j)}(z)
       +O(t^{-1/2}L_t\varphi(z)+t^{-b}B(z))\right).                \tag{10}
$$
Replacing $`t-1`$ by $`t`$ in the leading term is absorbed in the error. In particular $`H_1\ge c\varphi(z)/\sqrt t`$ and $`|H_j|\le L_t t^{-j/2}\varphi(z)`$. In the upper bound we can restrict to $`u\le L_t/\sqrt t`$ and $`d(q)\le L_t/t`$: outside this range the displayed terms of (9), including an upper bound for the big-oh, are nonpositive. Indeed, after division by $`\varphi(z)/\sqrt t`$ their sum is at most
$`-c(u^2+d(q))+C' L_t u/\sqrt t`$ by (8) and absorption.

In this restricted range (9) becomes
$$
 D_q H=\frac{\varphi(z)}{\sigma\sqrt t}
 \left(-\frac{u^2}2-d(q)-\frac{z}{2\sigma\sqrt t}
                   \langle\delta,A^2\rangle\right)+o(s_t).         \tag{11}
$$
For instance the errors are bounded by $`L_t(t^{-2}\varphi(z)+t^{-b-3/2}B(z)+t^{-2}B(z))`$. Replace the mass of the inactive rows in a representation of $`q`$ by an input law yielding $`Q`$ at capacity. Since the positive $`d_i`$ have a fixed positive minimum if present, this changes $`\delta`$ by $`O(d(q))`$. It changes the quadratic and linear terms inside parentheses by at most $`L_t d(q)/\sqrt t`$, absorbed by $`-d(q)`$ for the upper bound. The new direction lies in $`K`$. Maximizing the remaining quadratic over $`K`$ gives exactly the claimed upper gain, by taking
$$
 \delta_*=\Pi_K(-z A^2)/(2\sigma\sqrt t).                           \tag{12}
$$
Indeed the maximum of $`\langle h,\delta\rangle-\|\delta\|^2/2`$ over $`K`$ is $`\|\Pi_K h\|^2/2`$, by the projection inequality on a cone. This optimizer is feasible for the lower policy: its only possible nonzero directions are the two fixed projections of $`\pm A^2`$, and each has a fixed representation by nonnegative multiples of active generators. When scaled as in (12), their coefficients sum to less than one for large $`t`$. Complete the mixture with a capacity achiever. Then $`d(q)=0`$ and (11) gives equality to the required accuracy.

**Outer region, $`|z|\ge\sqrt{\log t}`$.** In the lower policy take $`q=Q`$. The gain $`t^{-3/2}\varphi(z)a(z)`$ is already $`o(s_t)`$ here since $`b<1`$. For the upper sign we give the details that prevent atypical policies from benefiting from a tail of the barrier. On
$`\sqrt{\log t}\le |z|\le4\sqrt{\log t}`$ use the Gaussian part $`\Phi(z)+t^{-1/2}\varphi(z)(\alpha\log t+h(z))-D_0 t^{-b}\varphi(z)`$ of $`F_+`$. Its first space derivative at $`(t-1,x)`$ is $`(1+o(1))\varphi(z)/\sqrt t`$. For negative $`z`$ the $`B`$ term contributes a nonnegative derivative. For positive $`z`$ the restriction $`F_+(t,x)<1`$ implies
$$
 t^{-b}B(z)\le1-\Phi(z)+O(t^{-1/2} L_t\varphi(z))
                          \le C\varphi(z)/z .
$$
The absolute derivative of the $`B`$ term at $`(t-1,x)`$ is therefore $`O(\varphi(z)/(z^2\sqrt t))`$. Thus $`H_1\ge c\varphi(z)/\sqrt t`$ in either case. For $`j=2,3`$ the Gaussian part of $`H_j`$ is bounded by $`L_t t^{-j/2}\varphi(z)`$; the $`B`$ part is $`O(t^{-b-j/2}B(z)/(1+|z|)^j)=o(s_t)`$, so can be discarded in (9) since $`u,d(q)`$ are bounded. Absorbing as before leaves at most
$$
 \frac{\varphi(z)}{\sqrt t}
   \sup_{u\ge0}(-c u^2+L_t u/\sqrt t)+o(s_t)=o(s_t).
$$
For $`|z|\ge4\sqrt{\log t}`$ all the Gaussian derivative terms in (9) are $`o(s_t)`$ by exponential decay. In this range $`F_+(t,x)>1`$ for positive $`z`$ since the $`B`$ term dominates both the normal tail and the corrections. For negative $`z`$ its first derivative contribution is nonnegative and its next two derivative contributions are $`o(s_t)`$. This completes the outer bound.

Equations (6), (7) and (9) now give (4), for all $`t`$ above a fixed integer $`T`$. The lower control is uniformly near $`Q`$ since the only nonzero perturbations are (12) in the central region. We can enlarge $`T`$ whenever needed.

### 6. The terminal layer and maximal error

There are fixed $`T`$ as above and $`J_0>0`$ such that, for every real $`x`$,
$$
 F_+(T,x+J_0)\ge U(x),\qquad F_-(T,x-J_0)\le L(x).
                                                                    \tag{13}
$$
To check this, take $`T`$ sufficiently large. In $`|z|\le4\sqrt{\log T}`$ the Gaussian corrections are small relative to both normal tails by the elementary normal tail bounds; the extra $`T^{-b} B`$ in the upper barrier is positive and in the lower negative. Farther out this term dominates the small Gaussian tail and the Gaussian corrections. Thus $`F_+(T,y)>0`$ everywhere and is above one for all sufficiently large positive $`y`$. Also $`F_-(T,y)<1`$ everywhere and it is negative for all sufficiently large negative $`y`$. On the opposite ends, $`F_+(T,y)`$ at $`-\infty`$ and $`1-F_-(T,y)`$ at $`+\infty`$ have positive polynomial tails. For the first inequality in (13), on the set $`F_+(T,y)<1`$ the ratio $`e^{\sigma y}/F_+(T,y)`$ is therefore bounded; for the second, $`e^{-\sigma y}/(1-F_-(T,y))`$ is bounded where $`F_-(T,y)>0`$. Translating by sufficiently large $`J_0`$ proves both.

With $`t=n+T`$, (4) and (13) give the following sandwich, uniformly for any starting state $`x`$:
$$
 F_-(t,x-J_0)\le E_* L(x_n)
       \le E_* U(x_n)\le\sup_{\rm policies} E U(x_n)
       \le F_+(t,x+J_0).                                             \tag{14}
$$
Here the star uses (12) and the outer rule of §5 with the score translated by $`-J_0`$, and $`x_n`$ denotes the unshifted terminal state starting at $`x`$. The upper induction uses the trivial bound one wherever $`F_+\ge1`$. The gap in (14) is $`O(n^{-1/2})`$: the common part has space derivative $`O(t^{-1/2})`$ and $`b>1/2`$. In particular
$$
 E_*[e^{-\sigma x_n}1_{\{x_n\ge0\}}]=O(n^{-1/2}),                   \tag{15}
$$
since this integrand is bounded by $`U-L`$. For bounded $`x/\sqrt n`$ both sides of (14) equal
$$
 \Phi\left(\frac{x+\alpha\log n}{\sqrt n}\right)+O(n^{-1/2}).        \tag{16}
$$
This follows by expanding the shifted normal, using $`(\log n)^2/n=O(n^{-1/2})`$. The estimates need no arithmetic smoothing of the score law.

We detail a deterministic maximal-error conversion because a bare deletion using only average error could cost a logarithm. Use the star random tree ensemble of §3 with $`x=x_0`$. Fix a message and condition on **its own** random tree. Its probability of the hard event $`x_n\ge0`$ under the channel is at least
$$
 F_-(n+T,x_0-J_0)-Z,\qquad E|Z|=O(n^{-1/2}).                         \tag{17}
$$
Indeed use the lower inequality in (4) at each prefix with state $`s=x_{\rm prefix}-J_0`$. The row assigned by the own tree replaces the mixture expectation of $`F_-(t'-1,s+\xi_q)`$ there by the row expectation. Weight the difference (mixture minus row) by the channel probability of reaching the prefix for this tree and sum over prefixes. This gives $`Z`$ by telescoping an inequality, since (13) bounds the terminal function by the hard indicator. Here $`t'=n+T-j`$ at depth $`j`$. These summands are martingale differences as the tree is exposed by increasing depth: the weight only involves earlier assignments, and the fresh independent row is distributed according to the prescribed mixture. The unweighted difference is bounded by $`C_1/\sqrt{t'}`$ because $`\xi_q`$ is uniformly bounded for this policy and the first space derivative is $`O(1/\sqrt{t'})`$.

For all its mixtures $`P`$ we may assume
$$
 \sum_i P_i\sum_y W_i(y)^2\le\rho<1.
$$
In fact at a capacity achiever equality would require every used row to be deterministic; every such active row has $`A=0`$ on its support, contrary to $`V>0`$. Compactness gives the uniform bound for active mixtures near $`Q`$, increasing $`T`$ if necessary. Therefore the expected sum of squared prefix weights at depth $`j`$ is at most $`\rho^j`$, by conditioning one depth at a time. We have
$$
 E Z^2\le C_1^2\sum_{j=0}^{n-1}\frac{\rho^j}{n+T-j}=O(1/n),
$$
splitting at $`n/2`$. This proves (17).

For a whole realized code, also charge a message the channel probability that $`x_n\ge0`$ but at least $`d`$ competitors are compatible. By the other-tree estimate in §3 and (15), the expectation of this charge is $`O(n^{-1/2})`$. Consequently there is a deterministic realization with the message average of $`|Z|`$ plus charge at most $`C_2/\sqrt n`$. Retain at least half the messages with this sum at most $`2C_2/\sqrt n`$. Each retained success probability is at least the first term of (17) minus $`2C_2/\sqrt n`$. Deleting messages cannot hurt this guarantee: use any list rule including all compatible messages whenever there are at most $`d`$ of them. This proves (16) as a lower bound up to a fixed multiple of $`1/\sqrt n`$ for at least half the original code size.

Insert $`x_0=(nC-R)/\sigma`$ into (16). Taking $`R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+\sigma\alpha\log n`$ plus or minus a sufficiently large fixed constant brackets the optimal log size, since the normal density is bounded below on the relevant compact interval. Rounding $`d e^R`$ and losing a factor two cost $`O(1)`$ in the log. For the upper bound, sizes beyond the bracket can also be excluded by retaining an appropriate smaller subset of messages with smallest errors. This proves the feedback assertion of (2).

### 7. An independent no-feedback comparison

Put $`S=\sum_{j=1}^n g(Y_j)`$ and again $`R=\log(M/d)`$. We prove success $`\Phi((nC-R)/(\sigma\sqrt n))+O(n^{-1/2})`$ in the central range $`|R-nC|\le B_0\sqrt n`$, with the same factor-two allowance in size for deterministic maximal-error achievability. Constants may now depend on $`B_0`$.

For the upper bound let $`N`$ be the vector of output counts, use Euclidean norm for probability vectors in this section, and put $`H_y=\|N-nQ\|^2/n`$ for the output word. Choose a sufficiently small fixed $`\eta>0`$. For any code the successful mass on the event $`S<R+\eta H_y`$ is bounded by
$$
 E_{Q^n}\!\left[e^{S-R}1_{\{S<R+\eta H_y\}}\right].                \tag{18}
$$
Indeed at each output word the decoder lists at most $`d`$ compatible messages, each giving likelihood $`e^S Q^n(y)`$.

Here are the elementary probability estimates used twice. For independent bounded score summands with total variance at least $`c n`$, any interval of length $`l`$ has mass at most $`C(l+1)/\sqrt n`$ by Berry–Esseen. Moreover if $`q`$ is the mean output frequency vector and the variables come from independent output letters with these bounded scores, then
$$
 \Pr\{S\in I,\ \|N-nq\|\ge u\sqrt n\}
       \le C' (|I|+1)n^{-1/2} e^{-c' u^2}.                          \tag{19}
$$
Split the positions into two parts each with variance at least $`c n/3`$ for large $`n`$, possible since variances are bounded. One part must have at least half of the indicated count deviation from its own mean. Use Hoeffding on each coordinate in that part and condition on it to apply the interval estimate to the other. This proves (19), also for nonidentical letter laws.

Under $`Q^n`$ split (18) into unit intervals for $`S-R`$. Negative intervals sum to $`O(n^{-1/2})`$ by geometric weights. A nonnegative interval $`[j,j+1)`$ requires $`H_y>j/\eta`$; hence (19) gives a summable bound $`C' n^{-1/2} e^{j+1-c'j/\eta}`$ after fixing $`\eta<c'`$.

For the complementary event fix any codeword of input type $`P`$ and put $`q=PW`$, $`r=\sqrt n\,\|q-Q\|`$. Under that word, $`S`$ has mean $`n(C-d(q))`$ and variance
$$
 n v(P),\qquad v(P)=q A^2-\sum_i P_i d_i^2
                 = V+O(r/\sqrt n+d(q)).
$$
If $`\|q-Q\|`$ or $`d(q)`$ exceeds a fixed small constant, the probability of $`S\ge R+\eta H_y`$ is exponentially small. For the latter case use the mean loss and Hoeffding; for the former either the counts deviate by at least $`n\|q-Q\|/2`$ or the required threshold is raised by a positive constant times $`n`$. Otherwise we can assume $`v(P)`$ bounded above and away from zero. Write $`L_0=\eta r^2/4`$. Then
$$
 \Pr\{S\ge R+\eta H_y\}
 \le \Pr\{S\ge R+L_0\}+O(n^{-1/2}),
$$
since the missed interval $`[R,R+L_0]`$ requires $`\|N-nq\|\ge r\sqrt n/2`$ and (19) gives an error at most $`C'(1+r^2)e^{-c' r^2/4}/\sqrt n`$. By Berry–Esseen the displayed tail is at most
$$
 \Phi\left(\frac{nC-R-nd(q)-L_0}{\sqrt{n v(P)}}\right)+O(n^{-1/2})
 \le \Phi\left(\frac{nC-R}{\sigma\sqrt n}\right)+O(n^{-1/2}).
$$
Indeed changing the normal denominator on the central numerator costs at most $`C'(r/\sqrt n+d(q))`$ in its argument, absorbed up to $`O(1/\sqrt n)`$ by $`-c(\sqrt n\,d(q)+r^2/\sqrt n)`$. This bound is per codeword, so there is no price for summing over types.

For the lower bound draw independent codewords with iid coordinates from a capacity achiever. Under the joint ensemble the output law is $`Q^n`$ and the probability a different word is compatible equals $`e^{-S}`$. The mean charge for $`S\ge R`$ with at least $`d`$ competitors is $`O(n^{-1/2})`$ by the interval bound and summing $`e^{R-S}`$. For a fixed own word, $`S`$ has mean $`nC`$ because all its rows are active. Its variance per position is the empirical average $`\widehat V`$ of the row variances. For the random word $`E|\widehat V-V|=O(n^{-1/2})`$; the probability of $`\widehat V<V/2`$ is $`O(1/n)`$ by Chebyshev. Berry–Esseen on the other words shows that the expected absolute difference between the own-word probability of $`S\ge R`$ and the target normal probability is $`O(n^{-1/2})`$. Fix a realization and keep half the messages as in §6, charging this absolute difference plus the interference. Inverting the central bounds as there proves the no-feedback line of (2). $`\square`$
