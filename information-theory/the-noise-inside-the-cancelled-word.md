# The noise inside the cancelled word
## Exact one-event coefficients when a variance direction is missing or only sometimes visible

*Research draft. Proposed proof; no external review, formalization or claim of priority. The main inputs are [D, A disk bound for one event](a-disk-bound-for-one-event.md), [E, The exact value of one ring](the-exact-value-of-one-ring.md), and [G, An unbounded gap at fixed alphabet size](an-unbounded-gap-at-fixed-alphabet-size.md).*

> **导读**　假设这次发出的一串符号，本来平均会产生很高的得分波动。如果没响铃，它实际产生的波动还有可能比平均值更高。上一版上界只问：平均值这么高的计划，能藏住多少？这次再问：计划之外的噪声，会不会让它更容易暴露？答案在一类信道上恰好把原来的系数上界砍掉一半。
>
> 两个例子中上下界精确相等。一个是只能把方差调高、不能调低的信道。另一个里，输出并不总告诉你发的是哪一组；只要至少有一半的机会看到组号，同样能求出精确系数。比较仍只到 $`\log\log n`$ 一级，回传只按响铃次数计，不按传递的比特计。

### 1. A new upper envelope

Use the fixed finite discrete memoryless channel, no input constraint, and exact forward length $`n`$ of [D]. All positive probabilities in any output column $`y`$ equal $`w_y`$; impossible outputs are removed. Let $`Q>0`$ be the unique capacity-achieving output law, $`C`$ capacity in nats,
$$
  A=\log(w/Q)-C,\quad QA=0,\quad V=QA^2=\sigma^2>0,\quad
  a=-A^2/(2\sigma).
$$
Every row $`W_i`$ has $`W_i A\le0`$, with equality for active rows. In $`L^2(Q)`$ let
$$
 \begin{split}
 K&=\operatorname{cone}\{W_i/Q-1: W_i A=0\},\qquad
 b_e=\|\Pi_K(ea)\|,\qquad c_e=b_e^2/2\quad(e=\pm1),\\
 r(i)&=(V-W_i A^2)/(2\sigma),\qquad
 \nu^2=\max_{\pi:\ \pi W=Q}\sum_i\pi_i r(i)^2 .
 \end{split}                                                         \tag{1}
$$
Projection is metric. All the laws in this maximum are supported on active rows by $`QA=0`$, hence maximizing. As in [E, §1], $`\nu\le\min(b_+,b_-)`$. We allow $`\nu=0`$. Suppose at least one $`b_e`$ is positive.

A uniform message is sent with list size at most $`d\ge1`$, average or maximal error at most $`\varepsilon`$. Let $`M_0`$ be the no-feedback optimum, $`M_{\rm bell}`$ the optimum with one empty event and $`M_{\rm packet}`$ that with one event carrying the entire output prefix. After each forward letter the receiver may decide from its output history whether to send the event, respecting a hard limit of one on every path. Time and absence are observed without delay, not charged in bits. There is no nonlattice assumption.

For $`b\ge\nu`$ define a continuous function on $`0\le u\le\sqrt2`$. If $`b=0`$ put $`D_b(u)=0`$. Otherwise let $`\lambda=1-\nu^2/b^2`$ and set
$$
 D_b(u)=
 \begin{cases}
    \sqrt2\,b-u\sqrt{b^2-\nu^2}, &0\le u\le\sqrt{2\lambda},\\
    \nu\sqrt{2-u^2},&\sqrt{2\lambda}\le u\le\sqrt2 .
 \end{cases}                                                         \tag{2}
$$
At $`\lambda=0`$ or $`1`$ the endpoint definitions agree.

**Theorem.** Uniformly in $`d`$ and in $`\varepsilon`$ on compact subintervals of $`(0,1)`$,
$$
 \boxed{\displaystyle
 \limsup_{n\to\infty}\frac{\log(M_{\rm packet}/M_0)}{\log\log n}
    \le \max_{e=\pm1}\ \max_{0\le u\le\sqrt2}
                      \{c_e u^2+u D_{b_{-e}}(u)\}.}                  \tag{3}
$$
Here $`u`$ measures the size of the standardized score at the event in units $`\sqrt{\log\log n}`$. The term $`D_b`$ bounds the gain available from cancelling the old word at that score, before multiplying by $`u`$. The corresponding function in [D] is $`b\sqrt{2-u^2}`$, which is no smaller than (2). The two functions coincide for every $`u`$ if $`\nu=b`$.

The point of (2) is the conditional noise floor. For any sign $`d'`$ with $`b_{d'}=b>0`$, put $`F=\Pi_K(d'a)/b`$. For any maximizing input law $`\pi`$,
$$
     QF=Q(AF)=0,\qquad QF^2=1,\qquad
     \sum_i\pi_i\operatorname{Var}_{W_i} F
              =1-\sum_i\pi_i r(i)^2/b^2\ge\lambda .                  \tag{4}
$$
The identity uses $`b W_i F=d'r(i)`$ on the support of $`\pi`$, since projection gives the inequality $`b W_i F\ge d'r(i)`$ on active rows and its average is equality. The bound holds approximately for empirical input laws whose **output means** are close to $`Q`$, by compactness. In particular it is not an assumption about every row separately.

### 2. Two exact consequences

If $`c_+=0<c_-`$ then $`\nu=0`$. The right side of (3) is
$$
                       \max\{2c_-,\sqrt{c_-/2}\}.                     \tag{5}
$$
Indeed the positive-score branch maximizes $`b_-u(\sqrt2-u)`$ and the negative one $`c_-u^2`$. This is exactly the empty-event lower bound [G, (1)]. Thus **both** $`\log(M_{\rm bell}/M_0)`$ and $`\log(M_{\rm packet}/M_0)`$ equal (5) times $`\log\log n`$ up to $`o(\log\log n)`$, including deterministic maximal-error achievability. The claim here is directional: the argument does not give the same lower bound after reversing these signs.

For instance, in [C, Cancel the rare word](cancel-the-rare-word.md) the $`65\times14`$ table has $`c_+=0`$, $`c_-=(\log2)^2/16`$ and $`\sigma=(\log2)/\sqrt2`$. Thus the coefficient $`\sigma/4=0.122532\ldots`$ obtained there is **optimal**, even with a full prefix in the packet. For the two-copy $`65\times28`$ family of [G, (3)] with $`0<\rho<1`$, it is $`\rho\sigma/(4s_\rho)`$, since $`s_\rho^2\ge\rho`$ and $`\sigma<1`$. The limits are taken for each fixed table.

Next suppose $`b_+=b_-=b>0`$, $`c=b^2/2`$, and $`\nu^2\ge b^2/2`$. Then the exact coefficient for both models is
$$
                            c+\sqrt{c^2+\nu^2}.                       \tag{6}
$$
To see this, $`\lambda\le1/2`$. On the circular branch in (2) the maximum of $`cu^2+\nu u\sqrt{2-u^2}`$ occurs at $`u^2=1+c/\sqrt{c^2+\nu^2}\ge1`$ and equals (6). The linear branch of $`D_b`$ gives a quadratic objective with positive derivative at zero and nonnegative derivative at the join by agreement of first derivatives. Thus the earlier branch cannot increase the maximum. Apply [E, (2)] for the lower bound. The same argument works whenever $`\nu>0`$ and $`2\lambda\le1+c/\sqrt{c^2+\nu^2}`$.

Here is a family in which the projected direction is **not** recoverable from one output on every path. Use the eight inputs $`(s,i)`$ of [E, §2], $`s=\pm1`$, $`0\le i<4`$, $`p_s=1/4+s\delta_0/2`$ with $`0<\delta_0<1/2`$. Independently select a labeled branch:

* With probability $`\eta`$ use the old channel: output $`(s,k,i\bmod 2^k)`$ for $`k=0,1,2`$ of respective probabilities $`p_s,1-2p_s,p_s`$.
* With probability $`1-\eta`$ output just $`i`$.

Take $`0<\eta<1`$. The table has eight inputs and eighteen outputs. For the uniform input, information on the second branch is exactly $`2\ell`$ where $`\ell=\log2`$, so every row has mean $`C=2\ell`$ and $`V=\eta\ell^2/2`$. The variation among rows is $`r(s,i)=-s\eta\delta_0\ell^2/(2\sigma)`$. The projected function $`\Pi_K(a)`$ equals $`-s\delta_0\ell^2/(2\sigma)`$ on the first branch, zero on the second: it is generated by changing the two group weights uniformly in $`i`$, and the residual pairs to zero with every generator. All rows are used. Thus
$$
            b=\delta_0\ell/\sqrt2,\qquad
            c=\delta_0^2\ell^2/4,\qquad \nu^2=\eta b^2 .              \tag{7}
$$
In particular (6) holds for $`1/2\le\eta<1`$, and improves strictly on the old disk upper bound. The noiselessly visible group case of [E] corresponds to $`\eta=1`$ after deleting the unused branch.

### 3. Reduction to a stronger joint tail estimate

We use the converse experiment of [D, §§2–4] with the notation recalled here. Tapes may be fixed by averaging for this upper bound. Write $`H=\log n`$, $`h=\log H`$, $`G_1=\log(M_{\rm packet}/M_0)`$ for average-error optima; [P](the-price-of-row-variance-in-a-singular-channel.md) makes the choice of the no-feedback criterion immaterial to the coefficient. Use remaining time $`t`$, true input $`I_t`$, output $`Y_t`$, prefix filtration $`\mathcal F_t`$ and $`q_t=E(W_{I_t}\mid\mathcal F_t)`$, $`\delta_t=q_t/Q-1`$. With the bounded initial translation in [D, (2)],
$$
 \begin{split}
 x_n&=(nC-\log(M_{\rm packet}/d))/\sigma+\theta_0,\qquad
 x_{t-1}=x_t+(A(Y_t)-\log(q_t(Y_t)/Q(Y_t)))/\sigma,\\
 z_t&=x_t/\sqrt t,\qquad
 [Y]=\sqrt n\,EY/\varphi(\Phi^{-1}(\varepsilon)),\qquad
 \omega_t=L_t\varphi(z_t)/\sqrt t .
 \end{split}
$$
Here $`\Phi,\varphi`$ are the standard normal distribution and density, and $`L_t`$ indicates no exit through state $`t`$ from the window $`|z_t|\le\sqrt{\lambda_0\log t}`$ of [D], with $`\lambda_0>1`$. Stop at $`S=\lceil h^{k_1}\rceil`$, and take $`S_0=\lceil H^{k_0}\rceil`$ with the large powers of that paper.

Write $`\mathcal E`$ for the event that the receiver actually reports at a running state $`\tau`$ between $`n`$ and $`S`$. The following bounds are [D, (3), (6), (13)]:
$$
 \begin{split}
 \sum_{t>S}[\omega_t(\|\delta_t\|^2-q_t A)]&=O(h),\qquad
                 [1_{\mathcal E}\omega_\tau]\le1+o(1),\\
 G_1&\le \gamma h+o(h)+
       [1_{\mathcal E}\omega_\tau\{ f(z_\tau)-z_\tau B_\tau/\sqrt\tau\}],
                \qquad f(z)=c_{\operatorname{sgn}z}z^2 .             \tag{8}
 \end{split}
$$
Put $`f(0)=0`$. Here $`\gamma>0`$ is arbitrary. Fix a mesh $`0<\alpha<1/2`$ with blocks starting at $`s_j=\lfloor n(1+\alpha)^{-j}\rfloor`$ and ending at $`s_{j+1}`$ or $`S`$. For each message its first plan prescribes inputs on the branch of continued silence, completed arbitrarily on impossible prefixes. In each block truncate the $`r(I_t)`$ of this plan to zero **after** its signed partial sum first reaches absolute size $`M\sqrt{s_j h}`$, restarting at the next block. Take $`M`$ sufficiently large for $`\alpha,\gamma`$, at least $`10(1+\max b_e)`$. The remaining sum of these retained entries at $`t`$ is $`B_t`$, a function of the message and $`t`$ alone, with $`|B_t|\le C_\alpha M\sqrt{t h}`$. The event does not reset this old quantity. We use the same crossing convention as in [D].

Fix a sign $`e`$ with $`b=b_{-e}>0`$ and $`\lambda=1-\nu^2/b^2>0`$. The cases $`b=0`$ and $`\lambda=0`$ already have the bound required for their sign by [D, §§5,9]. For $`u>0`$, $`0<v\le\sqrt2`$, let
$$
        \mathcal H_{u,v}=
           \{\mathcal E,\ e z_\tau\ge u\sqrt h,\
                   -e B_\tau\ge b v\sqrt{\tau h}\}.
$$
We will show that whenever some $`y`$ satisfies
$$
              v\le y\le\sqrt2,\qquad
                   u^2+y^2-(y-v)^2/\lambda>2,                        \tag{9}
$$
the weight $`[1_{\mathcal H_{u,v}}\omega_\tau]`$ tends to zero for all sufficiently small fixed $`\alpha`$. More precisely one may omit the end blocks of [D, §5]. Those blocks contribute $`o(h)`$ to (8), which suffices; for $`u>0`$ they also have vanishing restricted weight. The precision in choosing $`\alpha`$ will depend only on the fixed strict margins and channel, not on $`M`$.

Let us derive (3) from this statement. On $`v\in[0,\sqrt2]`$ the maximum over $`y`$ in (9) of $`y^2-(y-v)^2/\lambda`$ equals
$$
 I_\lambda(v)=
 \begin{cases}
    v^2/(1-\lambda), &0\le v\le\sqrt2(1-\lambda),\ \lambda<1,\\
    2-(\sqrt2-v)^2/\lambda,&\sqrt2(1-\lambda)\le v\le\sqrt2 .
 \end{cases}
$$
For $`0<\lambda<1`$ take $`y=\min\{v/(1-\lambda),\sqrt2\}`$, and for $`\lambda=1`$ take $`y=\sqrt2`$. Thus $`u^2+I_\lambda(v)\le2`$ is precisely $`b v\le D_b(u)`$ for $`0\le u\le\sqrt2`$. For each fixed $`u>0`$ the case $`v=\sqrt2`$ is already excluded by (9).

For clarity about the order of limits, first fix a target tolerance. By [D, §5] the normalized score exceeds $`2`$ in absolute value only with negligible weight, and away from score zero $`v\ge2`$ is excluded by that paper for any mesh $`\alpha<1/2`$. More explicitly (its $`v`$ in (14) is $`2`$), the weight with $`|z_\tau|\ge u_0\sqrt h`$ and $`v\ge2`$ tends to zero for each $`u_0>0`$. Here $`v`$ denotes the actual normalized positive part of $`-eB_\tau/(b\sqrt{\tau h})`$. The same disk argument handles a zero $`b`$ with any positive threshold. Restrict first to the compact square of side two. On this square the points where $`c_e u^2+buv`$ exceeds the right side of (3) by at least the target tolerance have $`u`$ bounded away from zero. Each can be excluded using strictly smaller thresholds: the score alone if $`u>\sqrt2`$, or (9) if $`u\le\sqrt2`$, including a smaller $`v<\sqrt2`$ for $`v\ge\sqrt2`$. Continuity and compactness give a finite collection of tests; now choose $`\alpha`$ small enough, then $`\gamma,M`$ in (8). With these fixed, the part outside the square with very small $`u`$ can be made harmless by $`|B_t|\le C_\alpha M\sqrt{th}`$, using a smaller $`u_0`$ as necessary. Control the far score tail by [D, (7)] and the remaining large-score exceptions by [D, §6]. If $`\lambda=0`$, [D, (14)] on the finite mesh is used with its factor $`1+\alpha`$ before sending $`\alpha`$ down. Apply $`[1_{\mathcal E}\omega_\tau]\le1+o(1)`$, let $`\gamma`$ and the tolerance decrease to zero, and obtain (3). It remains to prove (9)'s exclusion.

### 4. Regular and irregular planned windows

Fix $`u,v,y`$ in (9), with strict margin. We write $`C_1`$ for constants depending only on the channel, possibly changing from line to line. Choose a small $`\zeta>0`$ depending on the strict margin and channel, with $`2\zeta<\lambda`$ and $`4\zeta<\min(v,y)`$. Choose $`\alpha`$ sufficiently small for $`\zeta`$, then $`M`$ as above. Use a fixed large lookahead $`k`$ and $`a_j=s_{j+k}`$; keep only blocks with $`a_j\ge S_0`$. The ratio $`a_j/s_j`$ is between two fixed positive constants and can be made arbitrarily small by increasing $`k`$. Denote $`T=s_j`$.

The event in block $`j`$ forces the message to have one of the following deterministic properties on the old plan:

1. In some block $`l=j,\ldots,j+k-1`$ an absolute partial sum from its start is at least $`M\sqrt{s_lh}`$, before truncation.
2. On some interval $`I`$ within the steps from $`T`$ to $`a_j`$, of length at least $`(1-\zeta)T`$, the sum of $`-e r(I_i)`$ is at least $`b(v-\zeta)\sqrt{Th}`$.

In the second statement $`I_i`$ denotes the planned row at step $`i`$. Indeed in the absence of a crossing the interval from $`\tau`$ to $`a_j`$ uses only raw entries, has length at least $`s_{j+1}-a_j`$, and the omitted tail is bounded by $`C_\alpha M\sqrt{a_j h}`$. First choose $`\alpha`$ small enough that the endpoint ratio consumes less than half the length and amplitude slacks, then take $`k`$ sufficiently large after $`M`$ is fixed. Include any crossing earlier in the event block in the first alternative. Call the union of the two properties $`E_j`$.

Use the earlier anchors $`r=4^l T`$, $`1\le l\le N`$, as in [D, §6], with a small fixed $`\delta>0`$ and then $`N`$ large depending on $`\delta`$. Omit the bounded number of top blocks needed to fit these anchors. Let $`J_r`$ indicate that at $`r`$ the process is running, no event has occurred, and $`|z_r|\le\delta\sqrt h`$. By [D, (18)–(19)] at least one such anchor exists except for $`o(1)`$ total event weight. Pointwise on the event and qualifying anchor,
$$
                   \omega_\tau\le C_{\alpha,N}
                                H^{(\delta^2-u^2)/2}\omega_r .        \tag{10}
$$
Our task is to bound the sum of the restricted anchor weights over message sets $`E_j`$.

For a planned word call the window from $`T`$ to $`a_j`$ regular if for every subinterval $`I'`$ of the window
$$
                      \left\|\sum_{i\in I'}(W_{I_i}-Q)\right\|_1
                                                \le\rho T .           \tag{11}
$$
Here $`\rho>0`$ is fixed sufficiently small after $`\delta,k`$. If (11) fails, some empirical interval output measure under the product of these rows is likely to fail the same test with threshold $`\rho T/2`$. This is an observable mark with $`Q`$-probability exponentially small in $`T`$; the number of intervals is at most $`T^2`$ and the alphabet is fixed.

Suppose now that the plan has the second property, is regular, and satisfies the row deficit bound from the anchor to $`a_j`$,
$$
                    \sum_{i=r,\ldots,a_j+1}(-W_{I_i}A)
                                      \le\delta\sqrt{a_j h}.         \tag{12}
$$
Fix an interval $`I`$ witnessing the property, depending on the message only. For $`F=\Pi_K(-ea)/b`$ we have
$$
 \begin{split}
       \sum_{i\in I} W_{I_i} F &\ge (v-2\zeta)\sqrt{Th},\\
       V_I=\sum_{i\in I}\operatorname{Var}_{W_{I_i}} F
                                    &\ge (\lambda-2\zeta)T,\\
       \left|\sum_{i\in I'}\operatorname{Cov}_{W_{I_i}}(A/\sigma,F)\right|
                     &\le C_1(\rho T+\delta\sqrt{a_j h})
                             \qquad(I'\subset I\text{ an interval}).
 \end{split}                                                         \tag{13}
$$
For the first line apply [D, (16)] to the sign $`-e`$ and use (12), taking $`\delta`$ sufficiently small for $`\zeta`$. For the second line the empirical row distribution on $`I`$ maps within $`\rho/(1-\zeta)`$ of $`Q`$ in total $`\ell^1`$ distance by (11). Compactness and (4) give average variance at least $`\lambda-\zeta`$ for small enough $`\rho`$, and $`(1-\zeta)(\lambda-\zeta)\ge\lambda-2\zeta`$. For the last line use $`Q(AF)=0`$ in (11); the product of row means is controlled by bounded $`F`$ and (12), since all $`W_iA\le0`$. Uniform control on **partial** intervals is needed here.

### 5. The second tilt

Fix a qualifying anchor prefix and a message of positive posterior mass in $`E_j`$. Under its product law of planned outputs through $`a_j`$, set
$$
            \widehat x_t=x_r+\sum_{i=r,\ldots,t+1} A(Y_i)/\sigma .
$$
The hidden trigger is the first state at which the running sum of row deficits from $`r`$ exceeds $`\delta\sqrt{a_jh}`$. It is deterministic for this plan. Use the following observable marks, none of which requires knowing the message:

* At halfway, $`\sum_{i=r,\ldots,r/2+1}(A(Y_i)/\sigma)^2\le3r/8`$.
* At $`a_j`$, some empirical interval fails (11) with threshold $`\rho T/2`$ in place of $`\rho T`$, using point masses at the observed outputs in place of row laws.
* At $`a_j`$, in any block $`l=j,\ldots,j+k-1`$ some interval of its steps gives a sum of $`F_{d'}=\Pi_K(d'a)/b_{d'}`$ at least $`3\sqrt{s_l h}`$ for either sign with $`b_{d'}>0`$.
* At $`a_j`$, some subinterval of the full window from $`T`$ to $`a_j`$ gives a sum of $`F`$ at least $`y\sqrt{Th}`$.

We claim that the product-law probability of reaching a trigger or a mark while $`|\widehat x_t|\le C_3\delta\sqrt{t h}`$ throughout, including the reached state, is bounded below by
$$
       H^{-C_4\delta^2-L_\zeta-o(1)},\qquad
              L_\zeta=\frac{(y-v+3\zeta)^2}{2(\lambda-2\zeta)} .      \tag{14}
$$
The constants $`C_3,C_4`$ do not depend on any fixed time ratios, on $`\rho`$, or on $`\delta`$.

Start with [D, §7]'s first-half procedure. If the first-half variance of $`A/\sigma`$ summed over the rows is less than $`r/4`$, keep the product law: the trigger or the first mark occurs by halfway with probability $`1-o(1)`$, with the required raw bound. Otherwise tilt all first-half rows by a common parameter in $`A/\sigma`$ to change the sum of their means by $`-x_r`$. This costs relative entropy at most $`C_1\delta^2 h`$ and keeps the raw mean within $`C_1\delta\sqrt{th}`$ through the first trigger or $`a_j`$. The first half ends before the test window, since $`r\ge4T`$. If (12) fails, use this procedure alone and stop for the claim at the trigger. In the remaining cases (12) holds. If (11) fails the second mark occurs with probability $`1-o(1)`$ without any further tilt by bounded independent sums. If the first property of $`E_j`$ holds, [D, (16)] for the appropriate sign gives a mean sum above $`4\sqrt{s_l h}`$ in its block because $`M\ge10(1+\max b_e)`$ and (12) holds. A zero projection in the required direction would force (12) to fail for small $`\delta`$. Thus the third mark occurs with probability $`1-o(1)`$, also without further tilt.

In the remaining case take the regular interval $`I`$ in (13). Independently of the first change, tilt the rows of $`I`$ by the common nonnegative parameter
$$
                          \theta=\frac{(y-v+3\zeta)\sqrt{Th}}{V_I}
$$
in $`F`$. The expected sum of $`F`$ increases by $`\theta V_I+O(T\theta^2)`$, hence is now at least $`(y+\zeta)\sqrt{Th}-O(h)`$. The fourth mark occurs with probability $`1-o(1)`$. By boundedness, the relative entropy of this additional tilt is
$$
              \tfrac12\theta^2 V_I+O(T\theta^3)
                             \le L_\zeta h+o(1).                      \tag{15}
$$
These estimates use $`T\ge H^{k_0}`$ and $`\theta=O(\sqrt{h/T})`$ with a constant that may depend on the fixed positive $`\lambda`$.

It remains to keep the score small throughout the test. By Taylor and the third line of (13), at any intermediate state the extra change of raw mean caused by this tilt has magnitude at most
$$
              C_1\{\theta(\rho T+\delta\sqrt{a_j h})+T\theta^2\}.
$$
The last two terms after expansion are $`O(h)=o(\delta\sqrt{a_jh})`$. Choose $`\rho`$ so small, using the fixed lower bound for $`a_j/T`$, that the first term is at most $`\delta\sqrt{a_jh}`$. Thus the new raw mean still satisfies the claim's bound with a channel constant. Under all the tilted laws the centered fluctuations are maxima of bounded independent partial sums; their probability of exceeding $`\delta\sqrt{a_jh}`$ is $`o(1)`$ by the maximal second moment inequality since $`r/a_j`$ is fixed. This also verifies the first-half statements above, with the bounded overshoot of the row deficit at the trigger. In every case the desired event has probability $`1-o(1)`$ uniformly under a product law of entropy cost at most $`(C_4\delta^2+L_\zeta)h+o(1)`$. The binary relative entropy inequality proves (14): dividing by $`1-o(1)`$ preserves the displayed coefficient. Replacing that success probability by $`1/2`$ in this last step would lose the result.

### 6. From an unobserved plan to the coding bound

Fix the same anchor prefix, now averaging over its actual message posterior. Use the watch of [D, §8]: stop upon failure of the raw bound, likelihood breach, a report, or a mark in §5, in that order for ties, otherwise at $`a_j`$. A breach means that the absolute running sum of $`\log(q_i(Y_i)/Q(Y_i))`$ from $`r`$ exceeds $`h^2`$. Do not use the hidden trigger in the stopping rule. Until and including the first report-producing step, the old plan agrees with the actual inputs. Thus coupling separately for every message as in [D, (23)] gives
$$
 \begin{split}
 H^{-C_4\delta^2-L_\zeta-o(1)}\Pr(E_j\mid\mathcal F_r)
 \ \le\ &\Pr(\text{breach, report or mark stop}\mid\mathcal F_r)\\
       &+\frac{E[\sum_{\rm watched}(-W_{I_i}A)\mid\mathcal F_r]}
                       {\delta\sqrt{a_j h}} .
 \end{split}                                                         \tag{16}
$$
An earlier trigger remains counted even if the visible watch later ends in raw failure. By [D, (24)], at all pre-steps and at a report stop, the weight is positive and $`\omega_r\le H^{C_5\delta^2}\omega_t`$, since $`x_t`$ differs from the raw trajectory by at most $`h^2/\sigma`$ there. Take $`\delta`$ sufficiently small for the stopped window. Again $`C_5`$ is independent of the time ratios.

Under the stopped independent reference $`Q`$, the first two marks have exponentially small probabilities in $`r`$ and $`T`$ respectively, with fixed constants. The third has probability $`O_k(H^{-(3-\zeta)^2/2+o(1)})`$ and the fourth $`O(H^{-(y-\zeta)^2/2+o(1)})`$ by [D, (26)]. In the latter two estimates one covers possible starting points by a fixed fine grid, pays oscillations at most $`\zeta`$ in the relevant units by the bounded-increment maximal bound outside a probability $`O(H^{-10})`$, and uses the variance-one exponential maximal bound at each grid point. In particular these are bounds for **all** subintervals even though a chosen witness for (13) was message-dependent.

The conditional relative entropy of the watch against this reference is at most $`C_1 E[\sum_{\rm watched}\|\delta_i\|^2\mid\mathcal F_r]`$. A positive breach has reference probability at most $`e^{-h^2}`$, a negative one actual probability at most $`e^{-h^2}`$. For the marks or positive breach, use the entropy inequality with test the indicator of their union, costing entropy plus $`(\exp(1)-1)`$ times reference probability. Integrate (16) against $`1_{J_r}\omega_r`$ in brackets. The watched-step restrictions are predictable, so the row deficit term uses $`-q_i A`$ in expectation. The pre-step and report weight comparisons and (8) bound the summed cost for energies and reports by $`O(h) H^{C_5\delta^2}`$: each state lies in only a bounded number of the tested ranges, depending on the fixed ratios. The number of anchor tests is $`O(H)`$ and each unrestricted anchor weight has bounded bracket. Hence
$$
 \sum_{j,l}[1_{J_r}\omega_r 1_{E_j}]
   \le C_* H^{C_6\delta^2+L_\zeta+o(1)}
             \left\{O(h)+H^{1-(y-\zeta)^2/2+o(1)}\right\},           \tag{17}
$$
where $`C_6`$ is independent of $`\delta`$ and all ratios, but $`C_*`$ may depend on every fixed parameter. The uniform little-oh terms here are for parameters held fixed.

Multiply (17) by the factor in (10). Since $`0<y-\zeta<\sqrt2`$, the dominant exponent is
$$
               1-\frac{u^2+(y-\zeta)^2}{2}
                      +L_\zeta+(C_6+1/2)\delta^2 .
$$
It is negative by (9) upon taking $`\zeta`$ small enough and then $`\delta`$ small. The choice of $`\rho`$ and the number of anchors affect constants, not this strict inequality. This proves the exclusion and completes the proof of (3).

The calculation used the conditional variance of an output test **within** a planned word. It did not assume that a transmitter can sample a hidden word conditioned on future channel noise. Which further parts of the upper envelope can be attained when (5) and (6) do not apply remains open here.
