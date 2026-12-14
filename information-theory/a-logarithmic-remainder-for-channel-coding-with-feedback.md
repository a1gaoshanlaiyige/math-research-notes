# A logarithmic remainder for channel coding with feedback
## Charging a covariance to a change of posterior means

*Research draft. Fixed finite discrete memoryless channels, no input constraint, fixed blocklength, noiseless output feedback. No external review or priority claim. The proof below does not use any other manuscript in the series.*

> **导读**　传输中的方差有两种：看到每个输入符号时的方差，和在达到容量的输入分布下平均后的方差。即使下一步的平均方差合适，也可能是落后的消息恰好在用高方差符号，领先的消息在用低方差符号。怎么给这种相关性定价？这里让输出参考分布随已收到的前缀改变，按一步成功率曲线的斜率重新称量消息，再跟踪两个分数的后验均值。若相关性强，观察下一符号就会显著改变后验均值；这个变化的平方足以支付相关性的收益。配合随剩余时间变化的修正，得到普通传输的对数级码长余项。所需条件是上方差为正；下方差可以是零。

### 1. Statement

Let W have finite alphabets, with rows $`W_x`$, and discard unused outputs. At step i the sender knows the message and $`Y^{i-1}`$ and picks an input. Conditional on that input and the past, the next output has the indicated row law. The receiver lists at most d messages after n steps. For $`1\le d\le M`$, let $`P_{\rm s}(n,M,d)`$ be the largest probability that the list contains the true message, uniform on the M possibilities. It suffices to use deterministic encoders and decoders for this average criterion, by fixing all random tapes. Logs are natural.

Write $`C=\max_P I(P,W)`$, where P runs over input laws, and $`\mathcal P_*=\{P:I(P,W)=C\}`$. Denote the common maximizing output law by $`Q_*`$. Set

```math
    v_x=\operatorname{Var}_{W_x}\log\frac{W_x(Y)}{Q_*(Y)},\qquad
    a^2=\min_{P\in\mathcal P_*}Pv,\quad
    b^2=\max_{P\in\mathcal P_*}Pv,\qquad 0\le a\le b .              \tag{1}
```

Suppose throughout that $`b>0`$. Use the standard normal distribution function $`\Phi`$ and put

```math
 F(z)=
 \begin{cases}
    \dfrac{2b}{a+b}\Phi(z/b),&z\le0,\\
    1-\dfrac{2a}{a+b}\Phi(-z/a),&z>0,
 \end{cases}                                                       \tag{2}
```

with second branch one for $`a=0`$.

**Theorem 1.** Uniformly in M and d,

```math
 P_{\rm s}(n,M,d)
       = F\!\left(\frac{nC-\log(M/d)}{\sqrt n}\right)
                                  +O_W\!\left(\frac{\log n}{\sqrt n}\right).
                                                                    \tag{3}
```

Consequently the largest code size for ordinary transmission ($`d=1`$) with fixed error at most $`0<\varepsilon<1`$, average or maximal, satisfies

```math
       \log M^*_{\rm fb}(n,\varepsilon)
            =nC-\sqrt n\,F^{-1}(1-\varepsilon)+O_{W,\varepsilon}(\log n).
                                                                    \tag{4}
```

For $`a=0`$, the inverse at these levels is the unique negative solution.

For context, [Wagner, Shende and Altuğ, *A New Method for Employing Feedback to Improve Coding Performance*, Theorem 2 (13)](https://arxiv.org/pdf/1908.11428#page=5) give the second-order expression in (4) as an achievable term for $`a>0`$. Their [Theorems 3 and 4 and discussion after (14)](https://arxiv.org/pdf/1908.11428#page=6) distinguish between the single-dispersion converse and an upper bound using individual-row extrema. The switching principle and the formula (2) are not new. We prove a converse with (1), including when $`a=0<b`$, and match the bounds at logarithmic accuracy. There is no assertion of a particular third-order coefficient. The channel is fixed: constants need not be uniform as its entries vary.

Here is the strategy. Compare two experiments on the output tree: a real transmission and an auxiliary output law constructed at each prefix. Use a score for each message from the likelihood ratio of these experiments. In a one-step expansion of a smoothed success indicator, the linear term suggests a specific tilt of the message posterior, and this tilt determines the next auxiliary output law. The second-order term then leaves two covariances. We subtract from the smooth indicator an explicit quadratic function of two posterior averages. This gives a local inequality, not just a bound after averaging whole empirical types. Sections 3 and 4 give the scalar estimates, §5 proves the posterior inequality and §6 combines them.

### 2. Linear prices for the two variances

Strict concavity of output entropy and linearity of the subtracted conditional entropy give a common $`Q_*`$. It has full support: mixing in a small mass t of a row producing a missing symbol would gain order $`t\log(1/t)`$ against losses of order t. The directional derivatives toward the point inputs at a maximizer give

```math
       d_x=C-D(W_x\Vert Q_*)\ge0,\qquad
       C-I(P,W)=P d+D(PW\Vert Q_*),                                \tag{5}
```

where D is relative entropy and the identity follows by adding and subtracting the log density of $`PW`$. In particular all maximizing laws use only rows with $`d_x=0`$. The constraints $`P W=Q_*, P d=0`$ on the simplex describe exactly $`\mathcal P_*`$. Linear programming duality thus gives fixed vectors $`\lambda_-,\lambda_+`$ and a finite constant c such that for every x

```math
 \begin{split}
     v_x-b^2&\le \lambda_-\cdot(W_x-Q_*)+c d_x,\\
     a^2-v_x&\le \lambda_+\cdot(W_x-Q_*)+c d_x .                   \tag{6}
 \end{split}
```

Indeed dualize the equalities including total mass in maximizing $`Pv`$ and $`-Pv`$; the inequalities are the dual constraints on individual columns. Increasing c is harmless.

For any distribution $`\omega`$ on messages at a prefix, let P be the induced distribution of next inputs, and put

```math
         q=PW,\qquad Q=(q+Q_*)/2,\qquad g=C-I(P,W).
```

Consider the increment $`U=\log(W_x(Y)/Q(Y))-C`$ with $`Y\sim W_x`$, and write $`e_x=\mathbb E_x U,\ V_x=\mathbb E_x U^2`$. There is a constant depending only on W such that

```math
   |U|\le C_W,\qquad
   P e\le-g/2,\qquad
   |e_x|+|V_x-v_x|\le C_W(d_x+\sqrt g),\qquad P d^2\le C_W g .      \tag{7}
```

The first bound uses $`Q\ge Q_*/2`$ and only positive transitions. For the second,
$`P e=-g+D(q\Vert Q)\le-g+D(q\Vert Q_*)/2`$
by convexity. For the third, $`\|\log(Q/Q_*)\|_\infty\ll_W\|q-Q_*\|_1\ll\sqrt g`$ by (5) and Pinsker's inequality, and the unperturbed raw second moment is $`v_x+d_x^2`$. The last bound follows from (5) and boundedness of $`d_x`$.

### 3. A moving score and its derivatives

Use the variables t for remaining time including a buffer, and r for a real score. For $`a>0`$ let
$`\phi(t,y)=F(y/\sqrt t)`$.
For $`a=0`$ use the continuation $`\phi(t,y)=2\Phi(y/(b\sqrt t))`$ on both sides of zero; we will stop on the nonnegative side. Write $`v=b^2`$ for $`y<0`$ and $`v=a^2`$ for $`y>0`$, with $`v=b^2`$ everywhere in the continuation. At zero either **positive** adjacent value works. Then

```math
   \phi_y=\frac{2e^{-y^2/(2vt)}}{(a+b)\sqrt{2\pi t}},\qquad
   \phi_{yy}=-\frac{y}{vt}\phi_y,\qquad
   \phi_t=\frac v2\phi_{yy}.
                                                                    \tag{8}
```

The displayed derivatives are continuous at zero. In particular no third spatial derivative at zero is needed.

Let $`J=\log n,\ T=\lceil L_0 J\rceil`$ and $`T\le t\le T+n`$. Define

```math
 \begin{split}
   R(t)&=1+A(J^5/t)^{1/4},\qquad
   \delta(t)=K_1 R(t)/t,\qquad w(t)=t/R(t),\\
   u&=r/\sqrt t,\qquad
   H(t,r)=K u^6/R(t)^2,\qquad y=r+\sigma H(t,r),\quad
   L=y_r=1+\sigma H_r,\qquad
   \mu=\sqrt{(1+u^2)/t}.
 \end{split}                                                        \tag{9}
```

The sign $`\sigma=+1`$ is for the upper bound, $`\sigma=-1`$ for the lower. A step goes from $`(t,r)`$ to $`(t-1,r+U-\sigma\delta(t))`$; primes on functions below indicate evaluation at that next point, not differentiation. The choice of scale gives

```math
 \sum_{t=T+1}^{T+n}\delta(t)=O_W(J),
 \qquad 0\le w(t)-w(t-1)\le 2/R(t).
                                                                    \tag{10}
```

The sum follows by integrating $`t^{-5/4}`$ above T as well as $`1/t`$; the difference follows by differentiation.

Take a large fixed D and use a central region $`|u|\le D\sqrt J`$. The estimates also use its enlargement to $`2D\sqrt J`$. Constants are chosen in this order: D large for Gaussian tails, K large, $`K_1`$ large in terms of K, A large in terms of these, $`L_0`$ large last. All can depend on W. Below $`C_W`$ can change from line to line but the constants in local error bounds are independent of K and $`K_1`$ once A and $`L_0`$ are taken sufficiently large. The following facts justify this convention. Uniformly on the enlarged region:

```math
 \begin{gathered}
      |H_r|\le .01,\quad |H|\le .01 |r|,\qquad
      \mu,\ \delta,\ w\mu^3\quad\text{can all be made arbitrarily small},\\
   |H_t|\ll\mu,\quad |H_{rr}|\ll 1/\sqrt t,\quad
   |H_{rrr}|+|H_{tr}|\ll 1/t,\quad |H_{tt}|\ll \mu/t .
                                                                    \tag{11}
 \end{gathered}
```

Indeed $`|H_r|=6K|u|^5/(\sqrt t R^2)`$ and $`\sqrt t R^2\ge A^2J^{5/2}`$. Higher spatial derivatives follow similarly. Also
$`tH_t=(-3+(R-1)/(2R))H`$, with $`H/t\ll\mu`$.
Finally $`w\mu^3=(1+u^2)^{3/2}/(\sqrt t R)\ll_D 1/(A L_0^{1/4})`$, and $`\delta\ll K_1(1/T+A/L_0^{5/4})`$.

On this region write

```math
 \begin{split}
   f(t,r)&=\phi(t,y),\qquad l(t,r)=\phi_y(t,y)L,\\
   B_-(t,r)&= L(-y)_+/t,\qquad B_+(t,r)=L(y)_+/t.                  \tag{12}
 \end{split}
```

In the case $`a=0`$ only $`B_-`$ is used. The lower bound needs only f. For $`|u|>D\sqrt J`$, take f to be 0 on the negative side, 1 on the positive side, and set l and the B's to zero, except when explicitly computing with the smooth extensions. For $`a=0`$ only negative scores will be active. A special rule for crossing zero is given below.

### 4. One symbol

For now work at a central point and use the formulas on the enlarged region at the next point. A bounded step stays in this enlargement. For $`a=0`$ the current r is negative, and we use the continuation at the next point, even if it crosses zero. In this case use the **signed** continuation $`B'_-=-L'y'/(t-1)`$ when estimating changes of B.

For a row x and the law of U in §2 put

```math
              J_x=-\frac{Ly}{2vt}(V_x-v).
```

We will use

```math
 \sigma\mathbb E_x(f'-f)
     \le l\left(\sigma e_x-\frac{\delta}{2}
                  -\frac{H}{2t}+C_W\mu^2+\sigma J_x\right).          \tag{13}
```

Here and below we take n sufficiently large in terms of W. To prove this, (11) gives

```math
 y'-y=LU+\sigma(-L\delta-H_t+H_{rr} U^2/2)
                         +O_W(\mu^2+\mu\delta),
 \quad
 (y'-y)^2=L^2 U^2+O_W(\mu+\delta).
```

By (8), on a bounded neighborhood in time and space the values of $`\phi_y`$ are comparable to its current value, and
$`(|\phi_{yyy}|+|\phi_{ty}|+|\phi_{tt}|)/\phi_y\ll_W\mu^2`$
on the smooth pieces. Integrating the bounds separately up to and from zero if necessary, we obtain

```math
 \frac{\mathbb E_x(f'-f)}{\phi_y}
     =L e_x+\sigma(-L\delta-H_t+H_{rr}V_x/2)
         -\frac{y}{2vt}(L^2 V_x-v)+O_W(\mu^2+\mu\delta).
```

After multiplication by $`\sigma`$, separate the last explicit term as
$`\sigma L J_x-\sigma y(L^2-1)/(2t)`$.
Since $`rH_r=6H`$,

```math
       -H_t-\sigma y(L^2-1)/(2t)\le-2H/t.
```

Also $`H_{rr}=30K u^4/(tR^2)`$, so $`H_{rr}V_x/2\le H/t+C_W K/(tR^2)`$. The last term is covered by a small fraction of $`\delta`$ by taking $`K_1`$ sufficiently large compared to K. Taking $`\mu`$ sufficiently small then proves (13).

The lower bound will use (13) with $`\sigma=-1`$, $`Q=Q_*`$, and an input drawn from a maximizing law with variance v. Under this draw the averages of $`e_x`$ and $`J_x`$ are zero. Because $`1+u^2\le C(R+u^6/R^2)`$, the negative terms cover $`C_W\mu^2`$, giving

```math
                       \mathbb E f'\ge f.                          \tag{14}
```

For the upper bound let $`B`$ denote either of the functions used in (12), and set

```math
              D_l=(l'-l)/l,\qquad D_B=(l'B'-lB)/l .
```

At the central points with the same continuation convention we have

```math
 \begin{split}
       |D_l|&\le C_W\mu,\qquad |D_B|\le C_W\mu^2,\\
       |\mathbb E_x D_l|&\le C_W(\mu(|e_x|+\delta)+\mu^2),\\
       \mathbb E_x D_B&\ge -C_W(\mu^2(|e_x|+\delta)+\mu^3).          \tag{15}
 \end{split}
```

Indeed the first spatial derivative of l divided by l is $`O_W(\mu)`$ and its second spatial and first time derivatives divided by l are $`O_W(\mu^2)`$, by (8), (11). Its first spatial derivative is continuous through zero. For the signed functions $`l L(\pm y)/t`$ the corresponding bounds with the **same denominator l** are $`O_W(\mu^2)`$ and $`O_W(\mu^3)`$. These bounds hold also on each bounded step segment with the current l in the denominator. Taylor's inequality and the mean $`e_x-\delta`$ of the score change give (15). Where the positive part is used, the absolute change estimate follows by Lipschitz continuity; for the lower estimate use whichever of the signed function and zero attains the current maximum and keep that branch for the step. In particular no local time estimate at the switching point is needed.

The outer cut at $`D\sqrt J`$ costs $`O_W(n^{-12})`$ in each absolute one-step inequality for f, l and $`lB`$, including entry from outside. More precisely, if a step crosses this cut, both normalized scores have the same sign and magnitude at least $`D\sqrt J/2`$. Thus f differs from the corresponding endpoint by $`O_W(n^{-12})`$, and l and $`lB`$ have this absolute bound, by (8), (11) and the choice of D. We use this observation **before** division by any l or any sum of l's. For $`a=0`$ this assertion is needed only at the negative outer cut.

### 5. A gain from the observation of the next letter

Take $`\sigma=+1`$. Fix a deterministic code and a prefix of positive probability in the true experiment. Write $`p_j`$ for the true posterior probability of message j, $`x_j`$ for its next input, and $`r_j`$ for its current score. The common initialization of these scores is given in §7. For $`a=0`$, stop a message permanently at its first nonnegative score, including at initialization. Give a stopped message $`f=1,\ l=B=0`$. It still participates in transmission and Bayes' formula.

Evaluate all functions at the current time and individual scores. Put

```math
       \Lambda=\sum_j p_j l_j,\qquad
       \omega_j=p_j l_j/\Lambda ,
```

and use this $`\omega`$ for $`P,q,Q,g`$ in §2. If $`\Lambda=0`$, use $`Q=Q_*`$ and take all sums weighted by $`\omega`$ to be zero. The next score for a live message changes by

```math
          \log\frac{W_{x_j}(Y)}{Q(Y)}-C-\delta ;
```

zero likelihood branches have zero future posterior and may be ignored. This is a recursive definition of a **single** reference transition Q, determined before Y is observed.

For $`\Lambda>0`$, let $`M_s=\sum_j\omega_j\mu_j^s`$. For each B put

```math
   m_B=\sum_j\omega_j B_j,\qquad
   m_{B,Y}=\frac{\sum_j\omega_j W_{x_j}(Y)B_j}{q(Y)},\qquad
   \Psi=\sum_B\Lambda m_B^2,\qquad
   S=\sum_B\mathbb E_q(m_{B,Y}-m_B)^2.                              \tag{16}
```

Use zero when the denominator vanishes and set $`\Psi=S=0`$ for $`\Lambda=0`$. Here $`m_{B,Y}`$ updates the old statistics using the experiment with prior $`\omega`$; $`\Psi'`$, on the other hand, uses the new true posterior and the **new** functions of the scores. All unmarked conditional expectations at this prefix are taken under the **true** predictive law $`\sum_j p_j W_{x_j}`$, not under q.

**Lemma 2.** We have

```math
  \mathbb E\Psi'\ \ge\ \Psi+\tfrac12\Lambda S
       -C_W\Lambda(M_4+\sqrt{g M_6}+\delta M_3)-O_W(n^{-10}),         \tag{17}
```

where all terms multiplied by $`\Lambda`$ are zero if it vanishes.

For the summand indexed by B, the tangent inequality for a square gives the lower bound

```math
      \sum_j p'_j l'_j(2m_{B,Y} B'_j-m_{B,Y}^2).
```

On taking expectation we can replace the posterior times the predictive law by $`p_j W_{x_j}(Y)`$. This also shows that an absolute error per message is averaged, not summed unweighted. If $`a=0`$ and a live message crosses zero, its actual tangent contribution is zero. The continuation used in §4 has $`l'_j>0,\ B'_j\le0`$; since $`m_{B,Y}\ge0`$, using this continuation can only lower the bound. Already stopped messages do not contribute. At the outer cut use the absolute errors in §4: the numbers $`m_{B,Y}`$ are uniformly bounded since $`B_j\ll_W\mu_j`$ on the central region. Thus we can restrict to currently central live messages and use (15) with total additive loss $`O_W(n^{-12})`$. The zero-$`\Lambda`$ case of (17) is immediate from nonnegativity.

If the functions l and B of the old scores were unchanged, the resulting bound would be
$`\Lambda\mathbb E_q m_{B,Y}^2=\Lambda m_B^2+\Lambda\mathbb E_q(m_{B,Y}-m_B)^2`$.
Write $`m=m_B,\ \Delta=m_{B,Y}-m`$. The correction divided by $`\Lambda`$ is

```math
 \mathbb E_{\omega W}\left[
       2mD_B-m^2D_l+2\Delta(D_B-mD_l)-\Delta^2 D_l
                    \right].                                      \tag{18}
```

In this expectation the message has law $`\omega`$ and then Y has its row law. We have $`m\ll_W\sqrt{M_2}`$ and $`\sum\omega_j e_{x_j}^2\ll_W g`$. By (15), Cauchy–Schwarz and monotonicity of moment norms, the first two terms in (18) have expectation at least
$`-C_W(M_4+\sqrt{gM_6}+\delta M_3)`$.
For example $`m\sqrt{M_4}+m^2\sqrt{M_2}\ll_W\sqrt{M_6}`$, and $`mM_2+m^2M_1\ll_W M_3`$. The cross term is bounded in absolute expectation by

```math
   \tfrac14\mathbb E_q\Delta^2+C_W
             \mathbb E_\omega(\mu^2+m\mu)^2
         \le \tfrac14\mathbb E_q\Delta^2+C_W M_4 .
```

The last term costs at most $`\frac14\mathbb E_q\Delta^2`$ by smallness of $`\mu`$ on the central region. Summing proves (17).

### 6. Paying for both covariances

Use the potential

```math
            \mathcal V=\sum_j p_j f_j-w(t)\Psi .                    \tag{19}
```

We claim the conditional inequality

```math
                   \mathbb E\mathcal V'\le\mathcal V+O_W(n^{-8}).    \tag{20}
```

First note that in the upper-bound case the variance term is exactly

```math
       J_{x_j}=\frac{B_{-,j}}{2b^2}(V_{x_j}-b^2)
                    +\frac{B_{+,j}}{2a^2}(a^2-V_{x_j}),
```

omitting the second term for $`a=0`$. By (6), (7) and $`B_j\ll_W\mu_j`$,

```math
          \mathbb E_\omega J_{x_j}
              \le C_W\sqrt S+g/8+C_W M_2 .                         \tag{21}
```

In detail, split $`W_{x_j}-Q_*`$ into $`W_{x_j}-q`$ and $`q-Q_*`$. The first difference in each output coordinate Y satisfies

```math
        \sum_j\omega_j B_j(W_{x_j}(Y)-q(Y))
                       =q(Y)(m_{B,Y}-m_B).
```

Apply Cauchy–Schwarz under q. All other errors are bounded by a constant times
$`\mathbb E_\omega\mu_j(d_{x_j}+\sqrt g)\ll_W\sqrt{gM_2}`$;
use Young's inequality. This is where taking extrema over maximizing input laws rather than over individual rows enters the argument.

By Bayes' formula as in §5, (7), (13) and (21) imply

```math
 \mathbb E\sum_j p'_j f'_j-\sum_j p_j f_j
   \le \Lambda\left(-3g/8-\delta/2
       -\mathbb E_\omega H/(2t)+C_W M_2+C_W\sqrt S\right)
                     +O_W(n^{-10}).                                \tag{22}
```

At a stop for $`a=0`$, replacing $`f'=1`$ by the continuation gives an upper bound. The outer cut is paid as in §5, also proving (22) for $`\Lambda=0`$.

Subtract $`w'=w(t-1)`$ times (17) and use $`(w-w')\Psi\ll_W\Lambda M_2`$. For large n we have $`w'\ge w/2`$ by (10). The following bounds account for all positive terms, with constants allowed to change:

```math
 \begin{split}
    C_W\sqrt S&\le w'S/2+C'_W/w,\\
    C_W w\sqrt{g M_6}&\le g/8+C'_W w^2 M_6,\qquad
    w M_4\le M_2+w^2 M_6,\\
    C_W w\delta M_3&\le\delta/8 .
 \end{split}
```

For the last inequality use (11). Finally, pointwise,

```math
       \mu^2+w^2\mu^6+1/w
                 \le C\left(R/t+u^6/(tR^2)\right).                 \tag{23}
```

Choose K large enough to absorb the second summand into $`H/(2t)`$, then $`K_1`$ large enough for the first and for (13). Only then fix A and $`L_0`$ to give the smallness used above. The $`O_W(n^{-10})`$ errors are multiplied by at most $`n+T`$. This proves (20).

The subtraction in (19) cannot mask successes beyond the cut. By Jensen,

```math
          w\Psi\le w\sum_j p_j l_j \sum_B B_j^2
                      \ll_W \sum_{j:\,l_j>0} p_j l_j w\mu_j^2 .
```

For any such j, $`f_j\ge c_W l_j/\mu_j`$. Indeed, integrate the density in (8) from $`y-c/\mu_j`$ to y; its ratio to the endpoint density stays bounded below on that interval, since $`\mu_j^2\gg 1/t+y^2/t^2`$. By (11), $`w\mu_j^3`$ is as small as needed. Hence $`\mathcal V`$ is at least the total true posterior of all stopped messages and all messages beyond the positive outer cut.

### 7. Testing the code and constructing a code

Write $`R_*=\log(M/d)`$, $`h=4J`$, and choose a fixed $`D_1`$ so large that $`D_1 J>D\sqrt{TJ}`$ for large n. Let $`E_n=\sum_{t=T+1}^{T+n}\delta(t)`$. Start time at $`n+T`$. The upper bound uses the common initial score

```math
                r_0=nC-R_*+h+D_1J+E_n.
```

Initialize the posterior uniformly and form Q at each prefix by §5, setting it to $`Q_*`$ on impossible histories. This defines an everywhere positive probability law $`\mathcal Q`$ on full output strings by multiplying the transitions. Although its construction uses the code, its value at a given string does **not** depend on which message was sent. Let $`L_j(y^n)`$ be the string likelihood under message j. By summing over the decoder's lists,

```math
    \Pr\{\text{success},\ \log(L_j(Y^n)/\mathcal Q(Y^n))<R_*-h\}
              \le M^{-1}d e^{R_*-h}=n^{-4},                        \tag{24}
```

where j inside the probability denotes the true message. Otherwise on success the final score of the true message, if not stopped, is at least $`D_1 J`$. By the end of §6 and (20), the probability of success is at most $`\mathcal V_0+O_W(n^{-4})`$, and $`\mathcal V_0`$ is bounded above by the initial f, with the stopping convention.

The initial f with this score, or with all three positive shifts reversed for the lower bound, differs from $`F((nC-R_*)/\sqrt n)`$ by $`O_W(J/\sqrt n)`$ uniformly in $`R_*`$. Indeed the shifts cost this much by (10) and Lipschitz continuity. Replacing n in the denominator by $`n+T`$ costs $`O_W(T/n)`$ by boundedness of $`zF'(z)`$ on the two sides. At the central points, $`|H|\le .01|r|`$, so shifting r by H costs at most $`C_W |u|^6 e^{-c_W u^2}/\sqrt n`$ by the density, with K now fixed. The outer cut costs $`O_W(n^{-12})`$. This proves the upper bound.

For the other direction use

```math
     r_0=nC-R_*-h-D_1J-E_n,\qquad
     r'=r+\log(W_x(Y)/Q_*(Y))-C+\delta(t).
```

Generate a random encoding tree independently for each message, drawing an input at every output prefix conditionally on the previous symbols of that tree. At a negative score use a maximizing law of variance $`b^2`$; at a nonnegative score use one of variance $`a^2`$. Use either such law at impossible prefixes. When $`a=0`$, modify the rule by switching permanently to the zero-variance maximizing law on first reaching
$`r\ge-D_1J/2`$, including at initialization. Under that law the centered log ratio is zero almost surely, so the score from then on is nondecreasing.

Reveal only the true message's symbols, one by one as used, in the experiment averaging over the trees. Before any switch to zero variance, (14) applies, with only the absolute outer-cut error. Even outside that cut the chosen law may be taken according to the sign of r. When $`a=0`$, freeze the payoff f at the first switch. Except possibly for an immediate switch at initialization, a crossing of $`-D_1J/2`$ lands at a **negative** score, because steps are bounded. Thus the crossing step itself uses (14) with no clipping at zero. The frozen payoff is at most one. An immediate switch guarantees the desired threshold event, so in that case we can simply use payoff one from the start.

If the true final log ratio to $`Q_*^{\otimes n}`$ is less than $`R_*+h`$, the final score is below $`-D_1J`$; there was no zero-variance switch and the final payoff is zero. Thus, iterating (14) and comparing the initial score as above,

```math
     \Pr\{\log(L_j(Y^n)/Q_*^{\otimes n}(Y^n))\ge R_*+h\}
        \ge F((nC-R_*)/\sqrt n)-O_W(J/\sqrt n).
```

For each competitor, at every fixed output string, the ratio to $`Q_*^{\otimes n}`$ has expectation one over its independent tree. Indeed each node law induces $`Q_*`$, so along the fixed string each new factor has conditional expectation one, given the preceding draws. Conditional on the true message and output, the expected number of competitors reaching the threshold is therefore at most $`(M-1)e^{-R_*-h}`$. By Markov's inequality the probability of at least d such competitors is at most $`n^{-4}`$. List the d largest likelihoods. This gives the claimed lower bound after averaging, hence for some deterministic code, completing (3).

For fixed $`0<\varepsilon<1`$ the derivative of F at the corresponding quantile is strictly positive. Inversion therefore gives (4) under average error. For maximal error first use average error $`\varepsilon-n^{-1/2}`$; at least the fraction $`n^{-1/2}/\varepsilon`$ of messages have individual error at most $`\varepsilon`$. Retaining them costs $`O_\varepsilon(\log n)`$ in log size. The converse carries over immediately.

### 8. A strict difference between the variance intervals

Here is a channel with

```math
             0<\min_x v_x<a^2<b^2<\max_x v_x .
```

Start with the binary-output channel with rows $`(1,0),(1/2,1/2)`$. Its unique maximizing law puts masses $`3/5,2/5`$ on the two rows, giving output $`(4/5,1/5)`$. Both divergences are $`\log(5/4)`$, confirming optimality and uniqueness by the identity in (5). The two conditional variances are 0 and $`(\log 2)^2`$.

For a second channel use as rows all cyclic permutations of two ternary distributions

```math
       ((1-z)/2,(1-z)/2,z),\qquad (r,(1-r)/2,(1-r)/2)
```

of equal entropy, where z is sufficiently small and positive and $`1/3<r<1`$. Such an r exists by continuity and strict decrease of the second entropy on this interval. As z tends to zero the first entropy tends to $`\log 2`$, and the second parameter tends to the unique interior solution at that entropy. Thus the first variance of the log probabilities tends to zero but is positive for small positive z, while the second tends to a positive number. Write $`0<v_1<v_2`$ for these two variances. The maximizing output is uniform: all row entropies agree and uniform mixtures over either orbit attain it. Hence the variance interval of maximizing priors is $`[v_1,v_2]`$.

Use the product of these two channels. Mutual information is at most the sum of the marginal mutual informations by output entropy subadditivity, with equality for independent maximizing inputs. Consequently both input marginals in any maximizing law are maximizing, and the common output law is the product. Conditional variances add. Thus (1) is the interval

```math
        [v_1+(2/5)(\log2)^2,\quad v_2+(2/5)(\log2)^2],
```

while the individual row extremes give $`[v_1,v_2+(\log2)^2]`$. For example at $`R_*=nC+o(\sqrt n)`$ the profile at zero in (2) is strictly smaller with (1) than with these row extremes. Merely removing never-used symbols cannot explain the improvement: each of these symbols occurs in some maximizing input law.
