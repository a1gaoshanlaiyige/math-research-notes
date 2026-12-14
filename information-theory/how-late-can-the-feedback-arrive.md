# How late can the feedback arrive?
## A sharp delay law for singular channels with a sparse one-bit return link

*Research draft. Candidate proof, not externally reviewed or formalized. No priority claim. This note uses its companion [The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md), denoted by [P].*

> **导读**　如果每个信号要等 $`m`$ 个额外时隙才传回去，能保住多少反馈收益？在这里，接收方不必把所有观测都送回去。它可以先发一个短标签，之后只在预定时刻发一位，告诉发送方对当前得分的估计是偏高还是偏低。若无延迟时消息数之比是 $`n^\Delta`$ 的常数倍，延迟后就变成 $`((n+1)/(m+1))^\Delta`$ 的常数倍。即使允许前 $`n-m`$ 步使用完整无延迟反馈，只在末尾 $`m`$ 步切断，结果仍然一样。下面给出所需反馈位数的上界，不断言它必要。

### 1. Models and result

Fix a finite discrete memoryless channel $`W`$ without input costs. Delete impossible outputs. Assume that in column $`y`$ all positive entries equal $`w_y`$; this **singularity** is required on the whole table. Let $`C`$ be capacity, $`Q`$ the maximizing output law, and define
$$
 g(y)=\log(w_y/Q_y),\qquad A=g-C,\qquad V=QA^2=\sigma^2>0.
$$
Logs are natural unless marked otherwise. A row $`W_i`$ is active if $`W_iA=0`$; every other row has $`W_iA<0`$. In real $`L^2(Q)`$ put
$$
 K=\operatorname{cone}\{W_i/Q-1:W_iA=0\},\qquad
 \Delta=\frac{\|\Pi_K(A^2)\|^2+\|\Pi_K(-A^2)\|^2}{16V}.
$$
Here $`\Pi_K`$ denotes metric projection. See [P, §1] for these facts and conventions. In particular $`Q`$ is unique with full support, $`Q A=0`$, all capacity-achieving input laws use only active rows, and the channel has positive simple dispersion, not necessarily equal row variances.

A uniform message is sent in **exactly** $`n`$ forward uses. The decoder lists at most $`d\ge1`$ messages, with error defined by absence from the list. At delay $`0\le m\le n`$, an integer, compare the following experiments.

* **Cutoff.** Ordinary noiseless output feedback up through output $`n-m`$, inclusive. The encoder can choose the entire final word of length $`m`$ knowing that prefix, but gets no feedback from the final word.
* **Lag.** Before forward use $`i`$, the encoder knows the outputs up through $`\max(0,i-1-m)`$. In particular $`m=0`$ is ordinary feedback.
* **Bits.** Only one noiseless bit at each of at most
$$
 \left\lceil L_W\left(1+\log\frac{n+1}{m+1}\right)^2\right\rceil       \tag{1}
$$
  distinct prescribed output times. The bit after use $`i`$ is a function of outputs through $`i`$ and can first be used at forward use $`i+m+1`$. The times are fixed before transmission. There is no timing side channel.

Let $`M_\bullet^*(n,m,d,\varepsilon)`$ be the largest code size for the indicated experiment. The constant $`L_W`$ in (1) will be fixed depending only on $`W`$.

**Theorem.** In all three experiments, for either average or maximal error,
$$
 \boxed{\displaystyle
 \log(M_\bullet^*/d)=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
             +\Delta\log\frac{n+1}{m+1}+O(1).}                         \tag{2}
$$
The remainder is uniform in $`m,d`$ and in $`\varepsilon`$ on any compact subinterval of $`(0,1)`$, with constants depending on that interval and the fixed channel. The achievability is deterministic. The converse allows independent random tapes by conditioning and bounding average success. No nonlattice assumption is imposed. As usual $`\Phi,\varphi`$ are the standard normal distribution function and density.

Thus for fixed $`0<r<1`$ and $`m=\lfloor n^r\rfloor`$, a fraction $`1-r`$ of the logarithmic gain survives, to bounded error. A constant positive fraction of the block as lag reduces the gain to $`O(1)`$. For the disjoint union of one deterministic symbol and a $`2^k`$-ary erasure component with reveal probability $`1/k`$, [P, §2] gives $`\Delta=(k-1)(\log 2)^2/24`$. For instance $`k=51`$ and $`m=\lfloor\sqrt n\rfloor`$ give a ratio to no feedback of order $`n^{25(\log 2)^2/24}`$. This is a per-channel asymptotic, not an estimate uniform in alphabet size.

The strong experiment (cutoff) bounds the other two from above. We attain the same answer in the weakest (bits). The feedback budget is a sufficiency result. The first part of the proof prices an open-loop last block without losing a logarithm. The second part tracks the controlled score over geometrically decreasing time scales; bounded-error accuracy in (2) requires an integrated tracking cost bounded independently of the number of scales. An early hash is used not for this tracking but for deterministic maximal-error conversion.

Take a sufficiently large **fixed** integer $`m_0`$. It is enough to prove the bounds for $`m\ge m_0`$: for smaller $`m`$, use the full-feedback upper bound of [P] and simulate lag $`m_0`$ by waiting. For $`m\ge n/16`$ the lower bound already follows from no feedback in [P]. We can assume $`n`$ is large throughout; finitely many small blocklengths are harmless since $`d`$ messages can always be listed, and success is at most $`d|\mathcal Y|^n/M`$. For $`m\ge m_0`$ we use $`\log(n/m)`$ in place of the log ratio, at bounded cost.

### 2. An open-loop end bound uniform in the score

Set $`B(z)=(1+z^2)^{-2}`$. In this proof constants $`c,L,L_1,\ldots`$ in estimates are strictly positive and may change, and $`p`$ in polynomial factors denotes a fixed finite power that may increase. None depends on $`m,n,d`$ or the starting score.

For arbitrary $`s`$ equally likely messages sent open-loop in $`m`$ uses, let $`R=\log(s/d)`$ and $`z=(mC-R)/(\sigma\sqrt m)`$. We need the following bound **for every** $`z`$:
$$
 \text{average success}\ \le\ \Phi(z)+L m^{-1/2} B(z).                 \tag{3}
$$
For an iid $`Q`$ output word and $`S=\sum_{j=1}^m g(Y_j)`$, we also have
$$
 \left|\Pr\{S\ge R\}-\Phi(z)\right|
 + E[e^{R-S}1_{\{S\ge R\}}]\le L m^{-1/2} B(z).                        \tag{4}
$$

Here are details of the probability estimates. For independent, uniformly bounded summands with total variance at least $`c m`$, their standardized centered sum $`T`$ satisfies
$$
 |\Pr\{T\ge y\}-\Phi(-y)|\le L m^{-1/2}B(y),                          \tag{5}
$$
also for a strict tail. Indeed outside $`|y|\le A_0\sqrt{\log m}`$ for large fixed $`A_0`$, apply Hoeffding and the Gaussian tail bound. For $`0\le y\le A_0\sqrt{\log m}`$ tilt by $`\exp(y T-\Lambda(y))`$, $`\Lambda(y)=\log E e^{y T}`$. Uniformly on this interval,
$$
 \Lambda(y)=y^2/2+O(y^3/\sqrt m),\quad \Lambda'(y)=y+O(y^2/\sqrt m),
 \quad \Lambda''(y)=1+O(y/\sqrt m).
$$
Indeed the third derivative is a sum of tilted third centered moments of increments bounded in absolute size by $`L/\sqrt m`$. Under the tilt, Berry–Esseen gives an $`O(m^{-1/2})`$ distribution-function approximation by a normal with these last two parameters as mean and variance. Changing them to $`y,1`$ costs $`O((1+y^2)/\sqrt m)`$ uniformly, by differentiating the normal distribution function. Integrating $`e^{-y(T-y)}1_{\{T\ge y\}}`$, a bounded-variation test of variation at most two, and multiplying by $`e^{\Lambda(y)-y^2}`$ gives error $`O(m^{-1/2}(1+y^3)e^{-y^2/2})`$ against the corresponding normal tail. Strict inequalities work identically; reflect and complement for negative $`y`$.

For $`S`$ from independent output letters, with total variance at least $`c m`$, count vector $`N`$ and $`q=EN/m`$, either of the events
$$
 \|N-mq\|_{\rm E}\ge u\sqrt m,\qquad |S-ES|\ge u\sqrt m
$$
intersected with $`S\in I`$ for an interval $`I`$ has probability at most
$$
 L(|I|+1)m^{-1/2}e^{-c' u^2}.                                        \tag{6}
$$
Here $`\|\cdot\|_{\rm E}`$ denotes Euclidean norm. Split the positions into two parts each with at least one third of total variance, possible for large $`m`$ by boundedness. One part must have at least half the indicated deviation from its own mean. Condition on that part and use Hoeffding there (coordinatewise for counts); on the independent other part apply the interval estimate from ordinary Berry–Esseen. This proves (6), including for nonidentical distributions. For (4), use (5) and sum (6) with weights $`e^{-j}`$ over $`S-R\in[j,j+1)`$, $`j\ge0`$. When $`j+1\le\sigma\sqrt m|z|/2`$ use the score deviation factor $`e^{-c z^2}`$; the remaining geometric tail contributes at most $`L m^{-1/2}e^{-c\sqrt m|z|}`$.

To prove (3), first consider $`|z|\ge A_1\sqrt{\log m}`$ for a large fixed $`A_1`$. For positive $`z`$ use success at most one. For negative $`z`$, the successful mass with $`S<R-\sigma\sqrt m|z|/2`$ is at most $`e^{-\sigma\sqrt m|z|/2}`$, by the list size and the likelihood $`e^S Q^m`$ of a compatible word. The complementary event has probability at most $`e^{-c z^2}`$ under each word, by Hoeffding and $`ES\le mC`$. These suffice. We henceforth assume $`|z|\le A_1\sqrt{\log m}`$.

As in [P, §7], put $`H=\|N-mQ\|_{\rm E}^2/m`$ and fix $`\eta>0`$ small. The successful mass on $`S<R+\eta H`$ is bounded by
$$
 E_{Q^m}\left[e^{S-R}1_{\{S<R+\eta H\}}\right].
$$
On each unit interval $`S-R\in[j,j+1)`$ the bound before requiring score deviation is $`L m^{-1/2} e^{-c|j|}`$: for $`j<0`$ sum with the weight $`e^{j+1}`$, and for $`j\ge0`$ use $`H>j/\eta`$ in (6). If $`|j|+1\le\sigma\sqrt m|z|/2`$ we can keep also $`e^{-c z^2}`$, by taking the geometric mean of the count and score bounds **before** applying $`e^{j+1}`$, choosing $`\eta`$ sufficiently small. The remaining geometric tail again suffices. Thus this mass is at most $`L m^{-1/2}B(z)`$.

For the high part fix any word with input type $`P`$, set $`q=PW`$, $`r=\sqrt m\|q-Q\|_{\rm E}`$, $`b=-qA`$. Then $`0\le b\le L r/\sqrt m`$, and
$$
 ES=m(C-b),\quad \operatorname{Var}(S)=m v(P),\qquad
 v(P)=q A^2-\sum_i P_i(W_iA)^2=V+O(r/\sqrt m).
$$
For the last equality use $`\sum_i P_i(W_iA)^2\le L b`$. If $`r\ge c_0\sqrt m`$ for small fixed $`c_0>0`$, either $`\|N-mq\|_{\rm E}\ge r\sqrt m/2`$ or $`H\ge r^2/4`$; Hoeffding makes the high part exponentially small in $`m`$. Otherwise $`v(P)`$ is bounded above and away from zero. Set $`l=\eta r^2/4`$. We have
$$
 \Pr\{S\ge R+\eta H\}
    \le \Pr\{S\ge R+l\}+L m^{-1/2}B(z).                              \tag{7}
$$
Indeed the missed interval $`[R,R+l]`$ needs count deviation at least $`r\sqrt m/2`$, giving $`L(1+r^2)e^{-c r^2}/\sqrt m`$ by (6). This suffices when $`r\ge c_1|z|`$. Otherwise choose $`c_1`$ small: $`mb+l\le L\sqrt m\, r`$ forces score deviation at least $`\sigma\sqrt m|z|/2`$ on the interval, so (6) gives the desired estimate there too. Finally
$$
 \frac{\sigma\sqrt m z-m b-l}{\sqrt{m v(P)}}
 \le z+L |z| r/\sqrt m-c r^2/\sqrt m
 \le z+L_1 z^2/\sqrt m.
$$
Enlarge the event on the right of (7) to the standardized upper tail with threshold $`-z-L_1 z^2/\sqrt m`$. Apply (5) at **this** threshold. The shift changes $`\Phi(z)`$ by at most $`L m^{-1/2}B(z)`$ in the range considered, since the density along the shift is at most $`L e^{-c z^2}`$. Combining the bounds proves (3).

### 3. Pricing the prefix: the upper barrier and the tracking loss

Index a score $`x_t`$ by the number of remaining uses. Set $`R=\log(M/d)`$, $`x_n=(nC-R)/\sigma`$. For a predictive output law $`q`$ in the row hull, put
$$
 \xi_q(y)=\frac{\log(w_y/q_y)-C}{\sigma}\quad(q_y>0),\qquad
 x_{t-1}=x_t+\xi_q(Y),\qquad Y\sim q .
$$
In the cutoff converse use the actual conditional output law. As in [P, §3], after a prefix all compatible messages have equal posterior weight. If there are $`s`$ survivors, then $`x_t=(tC-\log(s/d))/\sigma`$, since the survivor count is multiplied by $`q_y/w_y`$. At $`t=m`$ these messages face precisely the open-loop bound (3).

Recall from [P, §§4–5] the functions
$$
 \begin{aligned}
 a(z)&=\|\Pi_K(-z A^2)\|^2/(8\sigma^3),\qquad
 \mu_3=Q(A/\sigma)^3,\qquad \alpha=\Delta/\sigma,\\
 f(z)&=a(z)+\mu_3(z^2-1)/6,\qquad h(0)=0,\\
 h'(z)&=2e^{z^2/2}\int_z^\infty(f(s)-\alpha)e^{-s^2/2}\,ds .
 \end{aligned}
$$
With $`z=x/\sqrt t`$ define
$$
 F(t,x)=\Phi(z)+t^{-1/2}\varphi(z)(\alpha\log(t/m)+h(z)).
$$
For $`\mathcal H=\partial_t-\partial_{xx}/2`$ we still have $`\mathcal H F=t^{-3/2}\varphi(z) f(z)`$; we have subtracted a multiple of the heat kernel. All estimates below hold uniformly for $`t\ge m+1`$.

**Upper barrier.** Write $`\eta_t=(m/t)^{1/8}`$ and use
$$
 G(t,x)=F(t,x)+t^{-1/2}\big[L_2\eta_t B(z)+D(1-\eta_t)\varphi(z)\big].
$$
Fix $`L_2`$ large enough so that $`G(m,x)`$ bounds the right side of (3), possible since $`\varphi h=O(B)`$. Then choose $`D`$ large and fixed. The heat operator on the added term gives
$$
 t^{-3/2}\eta_t\left[L_2(-5B/8-zB'/2-B''/2)+D\varphi/8\right]
 \ \ge\ c\,s_t,\qquad s_t=t^{-3/2}\eta_t B(z).                       \tag{8}
$$
Indeed the expression multiplying $`L_2`$ divided by $`B`$ tends to $`2-5/8>0`$ at both ends. In particular $`s_t\ge t^{-13/8}B(z)`$. We claim
$$
 E_q G(t-1,x+\xi_q)\le G(t,x)\qquad\text{if }G(t,x)<1                 \tag{9}
$$
for any $`q`$ in the hull. We detail the uniformity in $`m`$ of the argument in [P, §§4–5].

Under $`Q`$ the difference left minus right in (9) is
$`-t^{-3/2}\varphi(z)a(z)-\mathcal H(G-F)+o(s_t)`$ by third-order Taylor expansion as in [P, (7)]. The second time derivative, mixed derivative $`\partial_t\partial_{xx}`$ and fourth space derivative are bounded by $`L t^{-2}(1+\log t)B(z)`$; this follows as there since $`\log(t/m)\le\log t`$, $`\eta_t\le1`$, and $`|\partial_t^j\eta_t|\le L_j t^{-j}\eta_t`$. The factors are taken at fixed $`m`$. Put $`\delta=q/Q-1`$, $`u=\|\delta\|`$, $`b=-q A`$, $`J_q=D(q\Vert Q)+b`$, $`G_j=\partial_x^j G(t-1,x)`$. The difference in expectations under the two control choices, by [P, (8)–(9)], is
$$
 -J_q G_1/\sigma+\frac{G_2}{2\sigma^2}\langle\delta,A^2\rangle
       +O((u^2+b)|G_2|+u|G_3|)+o(s_t).                              \tag{10}
$$
The eighth-moment argument there bounds the Taylor remainder by $`O(t^{-2}(1+\log t)^p B(z))`$ uniformly even at zero output probabilities.

For $`|z|\le\sqrt{\log t}`$ the derivatives $`G_j`$, $`1\le j\le3`$, equal
$$
 t^{-j/2}\big[\Phi^{(j)}(z)+
   O(t^{-1/2}(1+\log t)^p\varphi(z)+t^{-1/2}\eta_t B(z))\big].
$$
Here $`B(z)/(\sqrt t\,\varphi(z))=o(1)`$ uniformly: split at $`|z|=\tfrac12\sqrt{\log t}`$. Thus $`G_1\ge c\varphi(z)/\sqrt t`$. Since $`J_q\ge c(u^2+b)`$, as in [P, §5] the upper maximum up to $`o(s_t)`$ can be restricted to $`u\le L(1+\log t)^p/\sqrt t`$, $`b\le L(1+\log t)^p/t`$; outside these bounds the leading expression including the big-oh is nonpositive. In that range (10) equals
$$
 \frac{\varphi(z)}{\sigma\sqrt t}\left(
       -u^2/2-b-\frac{z}{2\sigma\sqrt t}\langle\delta,A^2\rangle
       \right)+O(t^{-2}(1+\log t)^p B(z)).                          \tag{11}
$$
To maximize, replace the inactive row mass by a capacity law, changing $`\delta`$ by $`O(b)`$ since inactive rows have a fixed positive deficit. This costs at most $`L(1+\log t)^p b/\sqrt t`$ in the quadratic and linear terms inside parentheses, absorbed by $`-b`$. Maximizing over $`K`$ then gives at most $`t^{-3/2}\varphi(z)a(z)+o(s_t)`$.

For $`\sqrt{\log t}\le|z|\le4\sqrt{\log t}`$ the Gaussian part of $`G_1`$ is $`(1+o(1))\varphi(z)/\sqrt t`$. The $`B`$ part is nonnegative on the negative side; on the positive side $`G<1`$ implies $`t^{-1/2}\eta_t B(z)\le L\varphi(z)/z`$ by the Gaussian tail bound, so its derivative contribution is $`O(\varphi(z)/(z^2\sqrt t))`$. The $`B`$ parts of $`G_j`$ for $`j=2,3`$ have size at most $`L t^{-(1+j)/2}\eta_t B(z)/(1+|z|)^j=o(s_t)`$. The remaining upper estimate in (10) is at most
$$
 \frac{\varphi(z)}{\sqrt t}
 \sup_{u\ge0}[-c u^2+L(1+\log t)^p u/\sqrt t]+o(s_t)=o(s_t).
$$
For $`|z|\ge4\sqrt{\log t}`$ all Gaussian derivatives in (10) are $`o(s_t)`$, $`G`$ exceeds one on the positive side because $`\eta_t\ge t^{-1/8}`$, and on the negative side the $`B`$ derivative has favorable sign with higher derivatives still negligible. These estimates and (8) prove (9) after increasing $`m_0`$. Induct from (3) using the trivial bound one whenever $`G\ge1`$. Thus every cutoff code has success at most $`G(n,x_n)`$.

**Price of an approximate signal.** A different use of (11) is needed for the lower bound. Choose an estimate $`v`$ of $`z`$ with $`|v|\le L_3\sqrt{\log(2+t)}`$, with $`L_3`$ a fixed constant to be set later, and put
$$
 q/Q-1=\frac{\Pi_K(-v A^2)}{2\sigma\sqrt t}.                          \tag{12}
$$
This is an active mixture, with $`q_y\ge Q_y/2`$, upon increasing $`m_0`$. Indeed the only two possible nonzero directions are fixed projections of $`\pm A^2`$ with fixed conical representations; complete their small multiples with a capacity law. When the direction is zero we use a fixed maximizing input law $`P^*`$. For all real $`z`$,
$$
 E_q F(t-1,x+\xi_q)-F(t,x)
 \ \ge\ -L t^{-2}(1+\log t)^p B(z)
       -L t^{-3/2}\varphi(z)(z-v)^2.                                \tag{13}
$$
To see this, expand $`F`$ alone under $`Q`$ as above with error $`O(t^{-2}(1+\log t)^p B(z))`$, and use (11) with $`b=0`$ and the same error. The expansion now holds also outside the central range: the actual control has $`u=O(\sqrt{\log t/t})`$, the score increments are bounded, and all polynomial factors in $`z`$ times Gaussian derivatives are bounded by a constant times $`B(z)`$, also along bounded space shifts and unit time shifts. This uses no derivative lower bound. The quadratic $`\langle a_0,\delta\rangle-\|\delta\|^2/2`$ on $`K`$ with $`a_0=-z A^2/(2\sigma\sqrt t)`$ has maximum $`\|\Pi_K a_0\|^2/2`$. Using the optimizer for $`a_1=-v A^2/(2\sigma\sqrt t)`$ costs at most $`\|a_0-a_1\|^2`$, by subtracting the two optimization inequalities and using nonexpansiveness of projection. This proves (13) even if the formal optimizer at $`z`$ itself would be infeasible.

### 4. A mass bound on all prefix scales

Consider any adapted rule (12), now allowing $`v`$ to depend on the past observations. At remaining time $`t`$, write $`z_t=x_t/\sqrt t`$. For every $`m\le t\le n`$,
$$
 \sup_{a\in\mathbb R}\Pr\{|x_t-a|\le\sqrt t\}\le L\sqrt{t/n},
 \qquad E B(z_t)\le L\sqrt{t/n}.                                    \tag{14}
$$
This is under the predictive process $`Y\sim q`$, not under a particular deterministic codeword. Indeed conditional on the past, the increment has uniformly bounded magnitude, mean $`O(\log(2+t)/t)`$ and second moment $`1+O(\sqrt{\log(2+t)/t})`$ by [P, (8)].

To verify (14) use the positive kernel
$$
 P_s(x)=s^{-1/2}\varphi(x/\sqrt s)+s^{-3/4}B(x/\sqrt s).
$$
For any transition from $`s`$ to $`s-1`$, uniformly in $`x`$,
$$
 E_q P_{s-1}(x+\xi_q)\le
 (1+L(1+\log s)^p s^{-5/4})P_s(x).                                  \tag{15}
$$
In fact Taylor expansion to second order with bounded increments gives the change $`-\mathcal H P_s(x)+O(s^{-2}(1+\log s)^p B(x/\sqrt s))`$. To check the order, the first derivative is $`O(s^{-1}B)`$ and the second is $`O(s^{-3/2}B)`$, so the mean and second moment errors have the stated size; third space and mixed time-space derivatives are $`O(s^{-2}B)`$. The Gaussian part solves the heat equation. For the second part, $`-\mathcal H`$ gives $`s^{-7/4}(3B/4+zB'/2+B''/2)`$ at $`z=x/\sqrt s`$. The profile divided by $`B`$ tends to $`3/4-2<0`$, so its positive part is bounded by $`L\varphi(z)`$. Divide by the respective terms of $`P_s`$ to obtain (15). The factors in (15) have bounded product. Apply them to $`x_s-a`$ and use $`P_n\le L/\sqrt n`$ and $`P_t\ge c/\sqrt t`$ within distance $`\sqrt t`$ of the origin. Summing over intervals in the $`z_t`$ coordinate proves the second assertion.

### 5. Tracking a delayed score with deterministic bit times

Assume $`m_0\le m\le n/16`$ and put
$$
 J=J_0+\log(n/m),\qquad a=\lfloor n/4\rfloor ,
$$
where $`J_0\ge64`$ is a sufficiently large fixed constant. In the first $`a`$ and final $`m`$ forward slots always use $`q=Q`$. Throughout the prefix of length $`n-m`$ use (12) with $`v_t=0`$ in the first $`a`$ slots, and after them with the estimate below. The score starts at the public $`x_n`$ and evolves with the predictive laws $`q`$. Consequently the receiver can compute it exactly from its own observations and the known delays and rules.

Let $`i_0=a`$, $`t_0=n-a`$. Form deterministic sampling times recursively:
$$
 h_k=\lceil t_{k-1}/J\rceil,\quad i_k=i_{k-1}+h_k,\quad
 t_k=n-i_k\qquad(k\ge1).
$$
Here and only for the sampling sequence the subscript $`k`$ on $`t_k`$ indexes samples. Keep times $`i_k\le n-m-1`$. Write $`X_k=x_{t_k}`$, $`\widehat X_0=x_n`$. After use $`i_k`$, $`k\ge1`$, send one bit specifying the sign of $`X_k-\widehat X_{k-1}`$ (zero counts as positive). The receiver forms
$$
 \widehat X_k=\widehat X_{k-1}+b_k\,\operatorname{sign}(X_k-\widehat X_{k-1}),
 \qquad b_k=B_*\sqrt{h_k},
$$
with $`B_*`$ a sufficiently large fixed constant. The sender reproduces each update on reception. Before the next use at remaining time $`t`$ take the latest received index $`j`$ (zero if none), and set
$$
 v_t=\operatorname{clip}\big(\widehat X_j/\sqrt t,\ [-R_t,R_t]\big),
 \qquad R_t=L_3\sqrt{\log(2+\min(t,J))}.                              \tag{16}
$$
The clip maps to the nearest point in the interval. There are at most $`J\log(n/m)`$ sign bits, since each retained step multiplies remaining time by at most $`1-1/J`$. Section 6 adds a separate early label of $`\lceil2\log_2(n/m)\rceil`$ bits, unused in this control.

We prove the integrated estimate
$$
 \sum_{t=m+1}^n t^{-3/2} E[\varphi(z_t)(z_t-v_t)^2]\le L/\sqrt n.       \tag{17}
$$
For $`t\ge n/8`$, the weighted squared error has bounded expectation. In the first $`a`$ slots this is immediate. Afterwards, up to this early cutoff, a global second moment suffices. For every retained $`j`$ unroll the elementary error recursion as
$$
 |X_j-\widehat X_j|\le\max_{0\le k\le j} U_{k,j},\qquad
 U_{k,j}=b_k+\sum_{\ell=k+1}^j (|X_\ell-X_{\ell-1}|-b_\ell),
 \qquad b_0=|X_0-x_n|.                                                \tag{18}
$$
Indeed the update leaves error at most the larger of $`b_j`$ and the previous absolute error plus $`|X_j-X_{j-1}|-b_j`$. For any interval of $`h`$ transitions in the prefix whose largest and smallest remaining times are within a factor eight, its total score change $`D_h`$ satisfies
$$
 E\left[e^{|D_h|/\sqrt h}\mid\text{past}\right]\le L,\qquad
 E[|D_h|^p\mid\text{past}]\le L_p h^{p/2}                              \tag{19}
$$
for each fixed $`p>0`$, $`h\ge1`$. This follows by bounded martingale differences and the mean bound of §4: the drift costs at most $`L h\log(2+t)/t\le L'\sqrt h`$ if the smallest remaining time is $`t`$. In particular it applies to every single sampling interval, since $`h_k\le t_{k-1}/16`$ for $`m_0,J_0`$ sufficiently large. For $`t\ge n/8`$ and $`k\ge1`$ through the latest received sample, all $`h_k`$ concerned have square roots between $`v=\sqrt{\max(1,n/(8J))}`$ and $`4v`$. With $`\lambda=1/(4v)`$, (19) and conditional Jensen give
$$
 E\left[e^{\lambda(|X_\ell-X_{\ell-1}|-b_\ell)}
             \mid\text{past at } i_{\ell-1}\right]
     \le \exp(-(B_*-\log L)\lambda\sqrt{h_\ell})
     \le e^{-c}.                                                      \tag{20}
$$
Here and below $`B_*`$ is chosen larger than $`\log L+1`$ for the constant of (19). Thus the positive parts of $`U_{k,j}`$, $`k\ge1`$, have second moments at most $`L v^2 e^{-c(j-k)}`$ by iteration. For $`k=0`$ separate $`b_0`$, of second moment $`O(n)`$, and apply (20) to the sum alone. The maximum in (18) therefore has second moment $`O(n)`$, including the case $`j=0`$. So does $`x_t-X_j`$ by (19) if there has been a sample, or by the same estimate from $`i_0`$ if not. Since $`t\ge n/8`$, clipping can add at most $`|z_t|`$ to the normalized tracking error, harmless with the factor $`\varphi(z_t)`$. This proves the contribution of the early times to (17).

Now fix $`m<t<n/8`$. The latest received sample $`j`$ satisfies
$$
 t+m\le t_j\le(16/15)(t+m),\qquad
 0\le t_j-t\le m+L(1+t/J).                                          \tag{21}
$$
Indeed receipt means $`i_j\le n-t-m`$ and the next scheduled sample is later than that, even if it falls beyond the retained range. Use $`h_{j+1}\le t_j/16`$ and then $`h_{j+1}\le1+t_j/J`$. Since $`t_0\ge3n/4`$, $`j`$ is positive. In particular $`t_j<2.2t`$.

**Remote terms in (18).** We claim that the probability any term with $`t_k>4t`$ is positive is at most $`L e^{-4J}`$. In this case $`t_j<0.55 t_k`$. If $`t_k\le J`$, all following steps have length one and, for $`k\ge1`$, $`h_k\le2`$. Taking $`B_*`$ larger than twice the uniform increment bound, the deterministic decrements make the term nonpositive since $`j-k>0.45t_k`$ and $`t\ge m_0`$. The case $`k=0`$ here is impossible for large $`n`$ because $`J\le J_0+\log n`$.

If $`t_k>J`$, the next $`\lfloor J/8\rfloor`$ steps must occur before or at $`j`$: each costs at most $`h_{k+1}\le 2t_k/J`$, so these steps keep remaining time at least $`3t_k/4`$. Their lengths are at least $`3h_{k+1}/8`$. Choose $`\lambda=1/\sqrt{h_{k+1}}`$; all later lengths are nonincreasing. Use the first inequality of (20) at this $`\lambda`$ for every $`\ell>k`$. The product is at most $`\exp(-c_2(B_*-\log L)J)`$ for an absolute $`c_2>0`$. For $`k\ge1`$ we have $`\lambda b_k\le 2B_*`$ by the adjacent time ratio. For $`k=0`$ the initial $`a`$ steps are bounded, centered and iid, giving $`E e^{\lambda b_0}\le 2 e^{L J}`$ by Hoeffding's exponential bound and $`h_1\ge t_0/J`$. Thus we can choose $`B_*`$ large enough and then $`J_0`$ large enough so that the union bound over at most $`1+J^2`$ terms proves the claim. All moment constants here can be fixed before $`B_*`$: they use only the clipping bound and the channel.

**Recent terms in (18).** Write $`v=\sqrt{\max(1,t/J)}`$ again, now on this shorter scale. For $`t_k\le4t`$ we have $`k\ge1`$ and $`v\le\sqrt{h_\ell}\le4v`$ throughout $`k\le\ell\le j`$. As in (20),
$$
 E[(U_{k,j})_+^4\mid\mathcal F_{i_k}]
       \le L v^4 e^{-c(j-k)},                                        \tag{22}
$$
where $`\mathcal F_i`$ contains the observations through slot $`i`$. The location factor is essential. We have
$$
 \varphi(z_t)\le L B(X_k/\sqrt t)
           (1+|x_t-X_k|/\sqrt t)^4 .
$$
By (19) with $`h=t_k-t\le3t`$, the conditional eighth moment of $`1+|x_t-X_k|/\sqrt t`$ is bounded. Apply conditional Cauchy–Schwarz with (22), then (14) at $`t_k`$ using $`B(X_k/\sqrt t)\le B(X_k/\sqrt{t_k})`$. This gives
$$
 E[\varphi(z_t)(U_{k,j})_+^2]
     \le L v^2 e^{-c(j-k)/2}\sqrt{t/n}.
$$
Similarly, using the fourth moment in (19) for the change since sample $`j`$ gives
$$
 E[\varphi(z_t)|x_t-X_j|^2]\le L(t_j-t)\sqrt{t/n}.
$$
Both statements allow zero-length changes by convention.

On the exceptional remote event, the **clipped** weighted squared error is bounded by $`L(1+\log(2+J))`$; multiplying by $`L e^{-4J}`$ costs at most $`L J^{-1}\sqrt{t/n}`$ since $`t/n\ge m/n`$. Otherwise (18) needs only recent terms, whose squared maximum is bounded by the sum of their squared positive parts. Use (21) and nonexpansiveness of clipping, which adds at most $`(|z_t|-R_t)_+`$ to the error before squaring. Fix $`L_3`$ sufficiently large for
$$
 \varphi(z)z^2 1_{\{|z|>R_t\}}\le L(1/t+1/J)B(z)
$$
by Gaussian decay, and use (14). Altogether
$$
 E[\varphi(z_t)(z_t-v_t)^2]
   \ \le\ L\sqrt{t/n}\left(\frac1J+\frac{m+1}{t}\right).              \tag{23}
$$
Since $`\sum_{t=m+1}^n t^{-1}\le\log(n/m)`$ and $`\sum_{t>m}t^{-2}\le1/m`$, (23) and the early-time estimate prove (17).

### 6. From a noisy one-bit tracker to a deterministic code

The score $`x_t`$ for the lower bound is computed with the **prescribed** mixed laws $`q`$, not the actual survivor proportions of a fixed code. The encoder needs only the received signs to compute (12) and (16), not this exact score. The receiver knows both the true score according to the prescribed law and all the states the encoder can use.

Under the predictive process, from (13), (14) and (17), the sum of the expected nonnegative one-step losses on the right of (13) is $`O(n^{-1/2})`$, since $`\sum_{t>m}t^{-3/2}(1+\log t)^p`$ is bounded. On the last $`m`$ uses $`q=Q`$. Apply (4) with the prefix-dependent threshold $`mC-\sigma x_m`$; also $`|F(m,x_m)-\Phi(z_m)|\le L B(z_m)/\sqrt m`$. Using (14) at $`m`$ gives
$$
 \Pr\{x_0\ge0\}\ge F(n,x_n)-L/\sqrt n,\qquad
 E[e^{-\sigma x_0}1_{\{x_0\ge0\}}]\le L/\sqrt n.                      \tag{24}
$$
Here $`x_0`$ is the terminal score. This alone would suffice for an average-error argument. To keep the same logarithmic term under maximal error we add the following label.

**Code ensemble.** Fix $`l=\lfloor n/8\rfloor`$ and $`H=2^{\lceil2\log_2(n/m)\rceil}`$. Assign each length-$`l`$ output word an independent uniform label among $`H`$ choices. Send the label in binary in successive single-bit slots starting just after those $`l`$ observations, using for instance output times $`l+1,\ldots,l+\log_2 H`$. For large $`n`$ the last label bit is available before use $`a+1`$ since $`m\le n/16`$ and $`\log_2 H=O(\log n)`$. These slots are disjoint from the sign slots; all times and the label table will be fixed deterministically. This proves that (1) holds with a channel-dependent constant. Neither the label nor its table changes any $`q`$.

Conditionally on this table draw independently for each message:
1. An iid $`P^*`$ word of length $`a`$, ignoring all bits.
2. In each subsequent prefix slot through $`n-m`$, one independent row for each label and received sign transcript, using the representing law of (12) there.
3. For each label one independent iid $`P^*`$ word for the final $`m`$ slots, ignoring signs throughout that word.

Use the selected row or word along the observed bit transcript. These are fresh draws by time for any one realized path; the suffix word has independent coordinates. Thus, even given the label table, averaging the true message's tree over the ensemble gives exactly the predictive process. Conditional on a true path and the label table, each other message is compatible with probability
$$
 \prod (q_y/w_y)=\exp(-R-\sigma x_0),
$$
because a competitor follows precisely the bits prescribed by those same outputs and has independent choices along that path. Charge each message the probability, for its realized code, of $`x_0\ge0`$ with at least $`d`$ other compatible messages. The expectation of the charge is $`O(n^{-1/2})`$ by Markov's inequality and (24).

**Controlling each own tree.** For a fixed message let its own success test be the channel probability of $`x_0\ge0`$ with its own assignment tree fixed. We show it is at least
$$
 F(n,x_n)-Z-D',\qquad E|Z|\le L/\sqrt n,\quad D'\ge0,\quad ED'\le L/\sqrt n .
                                                                         \tag{25}
$$
Take $`D'`$ to be the sum of conditional expectations along its own paths of the nonnegative errors in (13) and the terminal comparison error $`L B(z_m)/\sqrt m`$. Its expectation has just been bounded in proving (24). To see (25), telescope (13) over the prefix and then use the lower half of (4) for the suffix. At each prefix replace the mixture expectation of $`F(t-1,x_t+\xi_q)`$ by the row expectation for this particular tree; at the suffix replace the mixed probability of passing the threshold by the probability for the particular suffix word. In both replacements collect the differences (mixed minus actual), weighted by the own-tree channel probability of reaching the corresponding prefix, in $`Z`$. Expose the table first, then the own assignments in order by forward time, and the entire suffix family last. Each time's weighted sum is a martingale difference: the weights depend only on previous assignments and the replacement uses fresh, conditionally correctly distributed rows or words. We must account for reuse of one assignment across many output histories.

At a single prefix the absolute row difference is at most
$$
 \begin{cases}
 L/t,&\text{first }a\text{ slots},\\
 L(1+\sqrt{\log(2+J)})/t,&\text{later prefix slots}.
 \end{cases}                                                          \tag{26}
$$
Indeed the first two space derivatives of $`F(t-1,\cdot)`$ are bounded by $`L/\sqrt t,L/t`$. All selected rows are active, so the $`A/\sigma`$ part of their increment has identical mean zero. Only $`-\log(q_y/Q_y)/\sigma`$ can contribute to the difference to first order. It vanishes in the first $`a`$ slots and is bounded by $`L R_t/\sqrt t`$ later by (12). The increments are bounded. This proves (26) by Taylor expansion. The first $`a`$ time layers therefore contribute $`O(1/n)`$ to $`E Z^2`$, regardless of assignment sharing.

Write $`p_b`$ for the channel probability of early label $`b`$ given the first word and the table. Distinct labels have independent assignment families thereafter. Conditional on earlier assignments and the table, the total prefix weight within a label is $`p_b`$. Thus the conditional variance for each later prefix time is at most the square of the second bound of (26) times $`\sum_b p_b^2`$. We have
$$
 E\sum_b p_b^2\le H^{-1}+\rho^l,\qquad
 \rho=\sum_i P_i^* \sum_y W_i(y)^2<1.                                 \tag{27}
$$
Indeed two independent channel realizations for the same first word have equal $`l`$-prefixes with mean probability $`\rho^l`$. If these differ their random labels coincide with probability $`1/H`$. Equality $`\rho=1`$ would require every used row to be deterministic and active, forcing $`V=0`$. Summing the variances for the later prefix gives at most
$$
 L(1+\log(2+J))(H^{-1}+\rho^l)/m=O(1/n),
$$
since $`H\ge(n/m)^2`$ and $`(m/n)(1+\log(2+J))`$ is bounded.

Finally, for a random iid $`P^*`$ suffix word, the mean squared difference of its passing probability from the mixture passing probability is $`O(1/m)`$ **uniformly** in the starting score. For each own word the mean sum is $`mC`$ and its variance per position is the empirical average $`\widehat V`$ of the row variances. Thus $`E(\widehat V-V)^2=O(1/m)`$ and $`\Pr\{\widehat V<V/2\}=O(1/m)`$. On the other words, ordinary Berry–Esseen gives error $`O(1/\sqrt m)`$ in approximating the word probability by a normal tail with this empirical variance. Replacing $`\widehat V`$ by $`V`$ costs at most $`L|\widehat V-V|`$ by uniform normal sensitivity on variances bounded below. The mean squared error from that fixed normal tail is $`O(1/m)`$; centering instead at the mixture cannot increase it. Within a label use Jensen's inequality with the weights of the prefix histories, and between labels use independence. The final conditional variance is at most $`L\sum_b p_b^2/m`$, of expectation $`O(1/n)`$ by (27). This proves (25).

Select a table and code whose message average of $`|Z|+D'`$ plus the interference charge is at most $`L/\sqrt n`$. Keep at least half the messages for which this sum is at most $`2L/\sqrt n`$. Keep the original public parameters and bit rules unchanged. A decoder that lists all compatible retained messages whenever there are at most $`d`$ gives each retained message success at least $`F(n,x_n)-2L/\sqrt n`$. This is a deterministic maximal-error code.

For bounded $`x_n/\sqrt n`$, both $`F(n,x_n)`$ and $`G(n,x_n)`$ equal
$$
 \Phi\!\left(\frac{x_n+\alpha\log(n/m)}{\sqrt n}\right)+O(n^{-1/2})
$$
uniformly in the indicated range, by expansion and $`(\log n)^2/n=O(n^{-1/2})`$. As in [P, §6], substitute $`x_n=(nC-R)/\sigma`$ and move $`R`$ a large fixed constant in each direction to bracket the required error, using a positive lower bound for the normal density on compact ranges. For the upper bound one may restrict a larger code to the indicated size by taking messages of smallest error. Rounding and deletion of half the messages cost only a bounded additive term in $`\log(M/d)`$. This proves (2). $`\square`$

The cutoff converse cannot by itself price the number of reverse bits: it gave the encoder all outputs of the prefix. A separate converse would be needed to decide whether order $`(1+\log((n+1)/(m+1)))^2`$ bits is necessary to stay within a constant factor of optimal.
