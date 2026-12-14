# A quadratic price for a weak output direction
## Two distances to extreme faces, and a change from a fourth power to a second power

*Research draft. Uses the variational formula in [S], and [H] and [W] only for the equal-variance comparison. No external verification or priority claim.*

> **导读**　同一信道里，达到容量的不同输入分布可能给出不同的第三矩，也可能使一条微弱的输出线索与得分相关。这里把一个随机优化的损失夹在两个有限凸优化结果之间。若线索逐渐变弱，还能读出损失首项，只需计算两个点到原点的距离。
>
> 最后构造一张固定大小的信道表。微调其中一个二元分量，就能让另一条输出线索的损失由四次变成二次。甚至只要行方差的差别趋于零比线索强度的平方慢，二次规律就还在。次序是先取码长极限，再动信道。

### 1. What is being priced?

Use natural logs. Consider a fixed finite discrete memoryless channel W without input cost, with fixed blocklength n and noiseless feedback of past outputs. Suppose there is a capacity-achieving input distribution positive on every input, with output law Q. Remove impossible outputs. On positive transitions put

```math
 I(x,y)=\log(W_x(y)/Q(y)),\quad U=(I-C)/\sqrt V,\quad
 v_x=E_x U^2,\quad w_x=\sqrt V E_x U^3/6 ,
```

where C is capacity and $`V>0`$ the variance of I, assumed the same under every capacity-achieving input law. The latter laws are exactly $`\mathcal P=\{P:PW=Q\}`$ in the input simplex, and $`E_x I=C`$ in every row. Assume some column has two different positive entries.

Let F be an orthonormal list spanning all output functions of zero mean under every row, in $`L^2(Q)`$. Solve $`W\ell=v-1`$ orthogonally to those functions. Existence follows by perturbing the positive maximizer in the kernel of the input-to-output map. With $`E_P`$ referring to $`P(x)W_x(y)`$, put

```math
 \begin{split}
 \theta&=\tfrac12\sqrt V\|\ell\|_2,\qquad
 b(P)=Pw-\tfrac12\sqrt V E_P[U\ell],\qquad c(P)=E_P[UF],\\
 \mathcal A&=\{(b(P),c(P)):P\in\mathcal P\},\\
 b_+&=\max b,\quad b_-=\min b,\quad
 \beta=2\varphi(1)(b_+-b_-),\quad A=\beta+\theta+\theta^2/2.
 \end{split}                                                        \tag{1}
```

Here $`\varphi,\Phi,\gamma`$ are standard normal density, distribution function and law. Always $`|c|\le1`$. In §§2–4 we work directly on a compact polytope $`\mathcal A`$ of such pairs; the dimension of c may be arbitrary finite.

For either average or maximal error at most $`\varepsilon\in(0,1)`$, with the receiver listing at most d messages, write $`M^*`$ for the optimal number of equiprobable messages. By [S, *A free signal in the third term of a feedback code*](a-free-signal-in-the-third-term-of-a-feedback-code.md), Theorem 1, for $`\theta>0`$

```math
 \log(M^*/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
                   +(\tfrac12+\Gamma)\log n+o(\log n).              \tag{2}
```

This is uniform over positive integers d and compact interior error ranges, with no need for randomized codes. The **deficit** is

```math
                         \Delta=A-\Gamma .
```

By [S, Theorem 2] it vanishes precisely when both b-extremes can be realized with c zero. We quantify this condition. Write $`s(x)=+`$ for $`|x|\ge1`$ and $`-`$ otherwise, and
$`d_s(b)=|b_s-b|`$
for $`s=+,-`$.

**Theorem 1.** For $`\theta`$ in any compact subinterval of $`(0,\infty)`$,

```math
      \Delta\asymp\sum_{s=+,-}\min_{(b,c)\in\mathcal A}
                                  (d_s(b)+|c|^2).                    \tag{3}
```

Constants need not depend on the polytope, its dimension or the channel.

**Theorem 2.** Fix a compact polytope $`\mathcal B`$ of pairs $`(b,u)`$ and use

```math
            \mathcal A=\{(b,\lambda u):(b,u)\in\mathcal B\},
                 \qquad \lambda\downarrow0 .
```

Let $`u_s`$ be the vector of smallest Euclidean norm at $`b=b_s`$, and $`D_s=|u_s|`$. Then for $`\theta`$ in any compact subinterval of $`(0,\infty)`$,

```math
 \boxed{\displaystyle
 \Delta=\frac{\lambda^2}{2}\int
            (\theta+x^2)D_{s(x)}^2\,d\gamma(x)+O(\lambda^3).}         \tag{4}
```

If $`\theta\to0`$ but $`\lambda^2=o(\theta)`$, the same formula holds with error $`o(\lambda^2)`$. In both statements one may translate the b coordinate and scale it by a positive factor bounded above and away from zero. The constants may depend on $`\mathcal B`$.

The term involving $`x^2`$ measures the drift a public observer can detect. The term involving $`\theta`$ is different. Part of the score noise must go to an output orthogonal to the one used to change the variance. A joint projection bound is needed even though the coder may send an arbitrary additional adapted signal in [S]. The error in (4) is for the limiting coefficient, **not** for growing blocklength and a moving channel together.

### 2. The experiment, two inequalities and the coarse estimate

For clarity we recall the continuous experiment of [S]. On $`[0,T]`$, with common filtration, use a predictable action $`(b_t,c_t)\in\mathcal A`$ and Brownian motions B scalar and W vector, each Brownian in that filtration, with $`d[B,W]_t=c_t\,dt`$. Let

```math
 \begin{split}
  X_0&\sim\gamma,\quad dX_t=-X_t\,dt/2+dB_t,\qquad
  dY_t=dW_t-c_t X_t\,dt .
 \end{split}
```

The symbol W will denote Brownian noise, not the channel, in the experiment. The initial score is in the time-zero information. Besides Y one may use any continuous adapted scalar signal Z, both starting at zero. Its joint cost with Y is
$`K=D(\operatorname{law}(Y,Z)\Vert\mathcal W)`$
against standard Wiener law in all the coordinates, required finite. Write

```math
 \begin{split}
 \mathcal L(X,Z)&=E[X_TZ_T]+\tfrac12\int_0^T E[X_t Z_t]\,dt,\\
 \langle f\rangle&=T^{-1} E\int_0^T f_t\,dt,\qquad \|f\|^2=\langle |f|^2\rangle,\\
 \mathscr D&=A-\langle b(X^2-1)\rangle+(\theta\mathcal L(X,Z)+K)/T .
 \end{split}
```

Then $`\Delta=\lim_{T\to\infty}\inf\mathscr D`$. Indeed the value before subtraction from A is subadditive before dividing by T, as in [S, §2]. The marginal X is stationary standard normal. The following arguments use no further channel hypotheses.

In the filtration of $`(Y,Z)`$ alone, called public, write

```math
             dY=dW^0+l\,dt,\qquad dZ=dW^1+l_1\,dt,
            \qquad 2K/T\ge\|l\|^2+\|l_1\|^2 .                       \tag{5}
```

The innovations $`(W^0,W^1)`$ are standard Brownian together in that filtration. This is [S, (6)] by testing predictable exponentials. In particular, for every bounded public predictable vector h,

```math
                       \langle h\cdot(l+Xc)\rangle=0 .              \tag{6}
```

This follows by comparing dY in the two filtrations, and extends to square-integrable h by approximation. We use

```math
    M_t=\int_0^t e^{-(t-r)/2}\,dW^1_r,\qquad e_t=X_t+M_t,\qquad
    D_b=\langle d_{s(X)}(b)|X^2-1|\rangle .
```

Do not assume that $`W^1`$ is a semimartingale in the larger filtration. By [S, (7)],
$`\mathcal L/T=T^{-1}E X_T M_T+\langle X M+X l_1\rangle`$;
this needs only the conditional mean of X in the larger filtration. Thus

```math
  \mathscr D+\theta/T
     \ge D_b+\tfrac12\|l\|^2+\tfrac12\|l_1+\theta X\|^2
                                    +\tfrac\theta2\|e\|^2 .           \tag{7}
```

Indeed $`\|M\|^2\le1`$ and $`|E X_T M_T|\le1`$. The last term was dropped in the equality test of [S].

For the other direction pick any two actions $`(b^{(s)},c^{(s)})`$, using the one indexed by $`s(X_t)`$. Then

```math
 \Delta\le D_b+\tfrac12\langle X^2 |c|^2\rangle+
                     \theta\langle1-\sqrt{1-|c|^2}\rangle .          \tag{8}
```

Here the terms on the right are standard normal integrals. To see this, start X independently of a Brownian vector whose first coordinate is B. Rotate the vector increments predictably to form $`(W,W^*)`$ so that
$`d[B,W]=c\,dt,\ d[B,W^*]=\sqrt{1-|c|^2}\,dt`$.
For instance take a measurable orthogonal completion with that first column. The rotated vector is Brownian by its brackets. Use
$`dZ=-dW^*-\theta X\,dt`$.
The cost divided by T is at most
$`(\theta^2+\langle X^2|c|^2\rangle)/2`$.
We use here a general bound: adding a square-integrable predictable drift to Brownian motion in any filtration costs at most half its expected squared energy in path entropy. Approximate the drift in mean square by simple predictable ones. On each step, conditional on the past, the Brownian path on the step has a deterministic shift given the chosen drift; relative entropy is half that step's energy by the Gaussian increment formula. Use convexity over hidden pasts, the chain rule and lower semicontinuity. Finally
$`\mathcal L/T=-\theta-\langle\sqrt{1-|c|^2}\rangle`$
by the product rule, giving (8).

Now choose the two minimizers in (3) to get its upper bound. For the reverse bound put $`Q_0=\mathscr D+\theta/T`$. For each sign choose a fixed nonnegative nonzero Lipschitz function f supported on a compact subinterval of $`(1,2)`$ for plus, of $`(0,1)`$ for minus. Average the actual action with weights $`X f(X)`$, dividing by its fixed positive normalizing integral. By (7) the averaged b has gap $`O(Q_0)`$ to the corresponding extremum. Its c has norm $`O(\sqrt{Q_0})`$: in (6) test with $`f(-M)`$ times a unit vector, replace $`f(-M)`$ by $`f(X)`$ in the Xc term at cost at most $`C\|e\|`$, and use (7). Convexity gives (3) on taking the limiting infimum. These estimates are independent of the dimension.

### 3. The noise that cannot be put into the extra signal

Take $`\mathcal A`$ as in Theorem 2 and put $`u=u_t`$, $`c=\lambda u`$; assume $`\lambda`$ small enough for feasibility. Write $`H_0=\max_{\mathcal B}|u|`$. Let

```math
        f(x)=u_{s(x)},\qquad
        U_0=\int |f|^2\,d\gamma,\qquad U_2=\int x^2 |f|^2\,d\gamma .
```

The upper bound in (4) follows immediately by (8) at the two minimizers on the extreme faces, with error $`O(\theta\lambda^4)`$. In particular for $`0<\theta\le C_*`$ it suffices to consider policies on arbitrarily large T satisfying

```math
             Q_0\le C'\lambda^2,\quad
             \|l\|=O(\lambda),\qquad
             \|e\|=O(\lambda/\sqrt\theta).                           \tag{9}
```

Indeed take almost minimizing policies as $`T\to\infty`$ for each fixed pair of parameters. In what follows terms $`o_T(1)`$ may depend on these fixed parameters.

The projection inequality on a closed convex set gives $`u_s\cdot u\ge D_s^2`$ on the s-face. There is a constant J such that throughout the polytope

```math
                     u_s\cdot u\ge D_s^2-J d_s(b).                  \tag{10}
```

It suffices to check all vertices, using the projection inequality on the face and increasing J for finitely many others. This is uniform under the allowed changes of b.

First use the public test $`-\lambda(-M)f(-M)`$ for the squared norm in (6). This means using $`2\langle l\cdot h\rangle-\|h\|^2\le\|l\|^2`$ with that h. Thus

```math
 \|l\|^2\ge\lambda^2
      \langle 2(-M)X f(-M)\cdot u-M^2 |f(-M)|^2\rangle .             \tag{11}
```

A second test is needed for the e term. Form a scalar public process

```math
             N_t=\int_0^t e^{-(t-r)/2} f(-M_r)\cdot dW^0_r .
```

Its conditional law at t given the entire path of M is centered normal with variance at most $`H_0^2`$, because $`W^0`$ and $`W^1`$ are independent Brownian coordinates in the public law. In particular $`\langle MN\rangle=0`$, $`\|N\|^2\le \langle |f(-M)|^2\rangle`$ by isometry and integration. The point of using this process is the identity

```math
 \langle eN\rangle
    =\lambda\langle f(-M)\cdot u\rangle
       -\langle e f(-M)\cdot(Xc+l)\rangle-T^{-1}E X_T N_T .         \tag{12}
```

In fact $`W^0=Y-\int l`$ **is** a semimartingale in the full filtration, with drift $`-Xc-l`$ and cross rate c with B. For the bounded predictable integrand in N, the two stochastic integrals agree: approximate by bounded simple public integrands in $`L^2(dt\,d\Pr)`$, using Cauchy–Schwarz on the drift. Use the product rule on XN, and (6) for $`M f(-M)`$. This proves (12). Despite the potential irregularity of Z in the full filtration, none of its increments are used in this product rule.

In particular

```math
 \begin{split}
 \|e\|^2\ge&
      \lambda^2\langle 2 f(-M)\cdot u-|f(-M)|^2\rangle
       +\|e-\lambda N\|^2\\
     &\quad -O(\lambda^2\|e\|)-o_T(1) .                              \tag{13}
 \end{split}
```

Expand the square and use (9), (12). In the absence of the public martingale N, using only (11) would miss a term of order $`\theta\lambda^2`$.

### 4. Crossing the two discontinuities

Let $`I_*={\bf1}_{s(X)\ne s(-M)}`$, suppressing time. Combine (7), (11) and (13). Replacing $`-M`$ by X outside the function f in (11) costs $`O(\lambda^2\|e\|)`$ by Cauchy–Schwarz, and the appearances of $`f(-M)`$ in both estimates can be replaced by $`f(X)`$ at cost $`O(\lambda^2\langle (1+X^2)I_*\rangle)`$. On this event $`|X|\le1+|e|`$, as one of $`|X|,|M|`$ is at most one. Use (10) to get

```math
 \begin{split}
 Q_0\ge{}&\tfrac{\lambda^2}2 (U_2+\theta U_0)
                  +\tfrac\theta2\|e-\lambda N\|^2\\
         &+ D_b-J\lambda^2\langle(X^2+\theta)d_{s(X)}(b)\rangle\\
         &- C_2\lambda^2\{\langle I_*\rangle+\|e\|+\|e\|^2\}
                  -o_T(1).                                        \tag{14}
 \end{split}
```

On the second line a negative net contribution requires
$`|X^2-1|<J\lambda^2(X^2+\theta)`$, hence $`|X^2-1|=O(\lambda^2)`$. This has probability $`O(\lambda^2)`$, so that line is at least $`-O(\lambda^4)`$.

In the regime $`\lambda^2=o(\theta)`$, (9) gives $`\|e\|=o(1)`$; also $`\langle I_*\rangle=o(1)`$ by cutting out a small neighborhood of $`|X|=1`$. This proves the little-oh statement. For $`\theta`$ bounded away from zero we save the full next power by retaining the square in (14). Given a fixed large K, either $`|e-\lambda N|\ge K\lambda`$ or on a crossing we have

```math
                     \big||M|-1\big|\le \lambda(K+|N|).
```

At times $`t\ge1`$ the latter event has probability $`O_K(\lambda)`$: M has uniformly bounded density and N conditional on M has a uniform Gaussian tail. For example split $`|N|`$ into unit intervals and integrate the conditional upper tails over the corresponding bands of M. Therefore

```math
          \lambda^2\langle I_*\rangle
               \le K^{-2}\|e-\lambda N\|^2+O_K(\lambda^3)+o_T(1).
```

Take K large enough for absorption. By (9) the remaining errors in (14) are $`O(\lambda^3)+o_T(1)`$. Taking the limit in T proves Theorem 2.

### 5. A family of fixed alphabet size

Here is an example where both the direction and its scale are visible, and varying an independent component changes the order of the loss. We use two tables of the kind in [*Rearranging rows changes the value of feedback*](rearranging-rows-changes-the-value-of-feedback.md), but include all checks for their application here.

An input to a table is a type (low or high) and a cyclic shift modulo 27. An output is a sign and a position modulo 27. Rotate both lists by the same shift. The entries below are numerators over 192; brackets indicate repetition:

```math
\begin{array}{c|cc}
 &+&-\\ \hline
 \text{low, both}&8^{[7]},2^{[20]}&8^{[7]},2^{[20]}\\
 \text{high, I}&16,4^{[18]},1^{[8]}&16,4^{[18]},1^{[8]}\\
 \text{high, II}&16^{[2]},4^{[13]},1^{[12]}&4^{[23]},1^{[4]} .
\end{array}
```

For a parameter $`0\le z\le1`$, use II with probability $`z^2`$, I otherwise; the table name is included in the output, and the same input is used in both. Zero probability tables are deleted. The row sign is fair in every table. Uniform shifts within either type induce the reference law (that choice of table and then uniform output within it). Write each numerator as $`2^{4-j}`$. In each row the mean and variance of j are $`11/6,35/36`$; its third raw moments are $`71/6,68/6`$ for low and high respectively, by summing the lists. Information equals a constant minus $`j\log 2`$. Thus the means and variances of information are common and the third central moment is strictly larger for high. Neither type's information law depends on z.

Take the product with a binary channel of Bernoulli rows, having success parameters

```math
              p+\xi,\quad 1-p,\qquad p=1/4,\quad 0\le\xi\le\xi_0 ,
```

where $`\xi_0>0`$ is small and fixed. Its output mean q at capacity satisfies

```math
       \log(q/(1-q))=\frac{H(p)-H(p+\xi)}{2p+\xi-1},                \tag{15}
```

where H is binary entropy in nats. This equates the two row divergences. The input law is unique and strictly positive since q is strictly between the two parameters at $`\xi=0`$ and hence nearby. As the means of information in the rows agree, the row variance is the variance under that row of the log likelihood ratio. For a Bernoulli row of parameter r it equals

```math
       r(1-r)\left[\log(r/(1-r))-\log(q/(1-q))\right]^2.
```

Writing $`h=\log((1-p)/p)`$, the derivative at zero of the first variance minus the second is

```math
             (1-2p)h^2-2h+16p(1-p)h q'(0)
                     = h^2/(1-2p)-2h>0,
```

since $`q'(0)=h/(4(1-2p))`$ and $`h>2(1-2p)`$.

In the product use Q the product of the two reference laws. The information adds, all row means agree and all laws inducing Q must use the same binary input marginal by invertibility. Thus there are capacity achievers positive on all inputs, and the dispersion $`V=V(\xi)>0`$ is constant on the optimal face and independent of z. Nonsingularity is immediate. The binary output alone suffices to solve the equations for $`\ell`$: the row variance discrepancy depends only on the binary input. Moreover all functions of this output are in the span of the row densities relative to Q, by averaging over uniform shifts and using binary invertibility. Thus this solution is already orthogonal to F. It follows from the variance derivative and uniform invertibility that

```math
             \theta(0)=0,\qquad \theta(\xi)\asymp \xi
                        \quad (0<\xi\le\xi_0).
```

The correction $`E_P[U\ell]`$ in b is constant on the optimal face: the table score centered at its own mean has conditional mean zero given both inputs and the binary output. Third centered moments add in every row. Consequently

```math
         b=b_-+r_0(b_+-b_-)
```

where $`r_0\in[0,1]`$ is the mass on high inputs. The gap is positive and bounded below uniformly since the table contributes a difference of $`(\log 2)^3/2`$ in the third central moment, divided by $`6V`$ in b.

**A scalar projection suffices.** For $`z>0`$ the output function

```math
       f_0={\bf1}_{\rm II}\cdot{\rm sign}/z
```

has zero mean under every row and Q-norm one. In every law on the optimal face,

```math
          E_P[U f_0]=\lambda r_0,\qquad
          \lambda=z\,c_\xi,\quad c_\xi=\frac{\log 2}{4\sqrt{V(\xi)}} .
                                                                    \tag{16}
```

In fact in table II the two high conditional means of j given sign are $`152/96,200/96`$; in all other cases they agree. Contributions of the binary information vanish. Moreover every $`r_0`$ can be realized with all other c coordinates zero: take independent optimizing binary input, table type of the prescribed mass and uniform shift. Then the conditional expected U given the output is a centered function of the binary output plus $`\lambda r_0 f_0`$. The former is orthogonal to F, and (16) follows also by projection.

Hence in the variational formula it suffices to use the segment

```math
        \big\{(b_-+r_0(b_+-b_-),\,\lambda r_0):0\le r_0\le1\big\}.   \tag{17}
```

Indeed projecting Y onto the indicated direction reduces entropy and keeps the required dynamics, while any policy for the segment lifts by the stated input choices with independent additional Brownian coordinates. At $`z=0`$ one may just omit the scalar coordinate or append an independent one. In general the same projection argument applies to any subspace whenever the projected actions lift with the discarded coordinates zero. For $`\theta=0`$ we use [H, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md), Theorem 1, in place of [S]. Its experiment in bridge law is just that of §2 with no Z or $`\theta`$ terms: change its physical time u to $`t=-\log(1-u)`$, rescaling Brownian increments by $`e^{t/2}`$, and apply the bridge change of measure [S, (15)] in either direction. Thus the same projection rule holds. Admitting Z at $`\theta=0`$ has no effect by projection and independent extension.

### 6. What turning on a row-variance difference does

Write $`\overline\Phi=1-\Phi`$. For $`\xi>0`$, (4) and (16)–(17) give

```math
  \Delta(\xi,z)
    = c_\xi^2 z^2\left[(1+\theta(\xi))\overline\Phi(1)+\varphi(1)\right]
                        +O_\xi(z^3).                                \tag{18}
```

The error can be replaced by $`o(z^2)`$ along any sequence with
$`z^2=o(\xi)`$ and $`\xi\downarrow0`$. In particular at any fixed such positive $`\xi`$ one can keep **all the corresponding row information laws** unchanged yet go from zero deficit at $`z=0`$ to a strict deficit at every $`z>0`$. The latter assertion for non-small z uses (3).

At $`\xi=0`$ we obtain instead

```math
   \Delta(0,z)\sim 2\varphi(1)^2 c_0^4 z^4\int_0^1 p_0(u)^2\,du,\qquad
   p_0(u)=u^{-1/2} E[Z{\bf1}_{|Z|\ge1}],\quad
                        Z\sim N(\sqrt u,1-u).                       \tag{19}
```

To verify that the fair-sign result [W, *The exact weak-flag penalty for feedback*](the-exact-weak-flag-penalty-for-feedback.md), Theorem 1, applies to this **coefficient**, first take $`z=1/D`$ for an integer D. Replace the table part by a single pair of lists of length $`27D`$ rotated modulo that number, with denominator $`192D`$. Concatenate one copy of II and $`D-1`$ copies of I for each type. Use the same independent binary component. The sign alone is now fair with correlations 0 and $`c_0/D`$. All row information laws are unchanged. Under the two independent maximizing choices used in §5 the conditional mean of U given the output is exactly 0 and $`(c_0/D)\,{\rm sign}`$, respectively: the symmetric binary channel at $`\xi=0`$ contributes zero, and the uniform shift averages over the full concatenated list. These facts give both (17) by the projection argument and the exact hypotheses of [W]. The alphabets can vary in [W], the scores are uniformly bounded and the third moment gap stays positive. Its coefficient formula for this direction, and existence at each D by [H], give (19) on this sequence.

Finally the deficit for (17) is nondecreasing in $`\lambda\ge0`$. In going to a smaller correlation, multiply Y by the ratio and add an independent Brownian motion times the complementary standard deviation. This preserves the required form of both drift and bracket, carries Wiener reference to Wiener reference and does not increase entropy, by data processing. The reward is unchanged, including if $`\theta>0`$ and Z is kept. Thus adjacent reciprocal integers squeeze (19) at all z tending to zero.

So this family has a quartic loss at zero variance difference and a quadratic loss even along sufficiently slowly vanishing positive differences. These statements describe the limiting third coefficient, with n sent to infinity first in each channel. They do not exchange the two limits or give a bounded remainder in (2).
