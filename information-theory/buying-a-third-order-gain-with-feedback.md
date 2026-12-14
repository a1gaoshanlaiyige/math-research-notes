# Buying a third-order gain with feedback
## A sharp skewness coefficient for controlled martingales and channels

*Research draft. Fixed blocklength and a fixed finite channel when taking the coding limit. No external verification or priority claim. All estimates needed in the proof are given here.*

> **导读**　即使每个输入符号给出的信息量都有同一个均值和同一个方差，反馈仍可能让能传的消息数多出一个多项式因子。关键是第三中心矩：离目标还差得远或已经大幅领先时，选偏度大的行；在目标附近，反而选偏度小的行。两种动作的分界距目标恰为剩余标准差。本文算出这多项式的指数，并给出全正、有理数的具体信道。更出乎意料的是，哪怕把容量和色散都固定为指定的正数，只让字母表变大，这个指数也没有常数上界。

### 1. Statement

All logs are natural. Write $`\Phi,\varphi`$ for the standard normal distribution function and density. Take a finite discrete memoryless channel with rows $`W_x`$. We shall require more than simple dispersion. Suppose there is a strictly positive output law Q such that, on positive transitions,

```math
   \iota(x,y)=\log\frac{W_x(y)}{Q(y)},\qquad
   \mathbb E_x \iota=C,\qquad
   \mathbb E_x(\iota-C)^2=V>0                                         \tag{1}
```

for every x. Here $`\mathbb E_x`$ uses $`Y\sim W_x`$. Set

```math
 k_x=\mathbb E_x(\iota-C)^3,\qquad k_-=\min_x k_x,\quad k_+=\max_x k_x .
```

For each sign require an input law $`P_\pm`$ supported on the corresponding extremal rows, inducing Q, with the reverse moment property

```math
  \mathbb E[\iota(X,Y)\mid Y]=C,\qquad
  \mathbb E[(\iota(X,Y)-C)^2\mid Y]=V
                    \quad\text{under }P_\pm(x)W_x(y).              \tag{2}
```

In particular $`C`$ is capacity: for any input law P one has $`I(P,W)=C-D(PW\Vert Q)`$, and equality is attainable in $`I\le C`$. Also $`C>0`$ by positive variance, and every maximizing law has information variance V. Condition (2) holds, for example, if we use two probability vectors of equal entropy and equal positive log-probability variance, each with all its cyclic translates, and take Q uniform. Use one orbit uniformly for each action; the conditional distribution of the information given the output is the same as its distribution for any fixed row in that orbit.

There are M equiprobable messages. In each of n slots the sender chooses a symbol knowing the message, and in the feedback setting also all past outputs. The receiver lists at most d messages, $`1\le d\le M`$. Write $`P_{\rm s}`$ for optimal average success or for optimal minimum success over messages. These statements hold for deterministic codes and also if randomization is permitted.

**Theorem 1.** Under (1)–(2) put

```math
             \beta=\frac{\varphi(1)}{3V}(k_+-k_-).
```

Uniformly in M and d,

```math
 P_{\rm s}(n,M,d)=
       \Phi\!\left(\frac{nC-\log(M/d)+(1/2+\gamma)\log n}{\sqrt{nV}}\right)
                           +O_W(n^{-1/2}),\qquad
 \gamma=\begin{cases}\beta&\text{with noiseless feedback},\\
                       0&\text{without feedback}.
        \end{cases}                                                \tag{3}
```

In particular, under average or maximal error, the largest size for ordinary decoding with fixed error at most $`0<\varepsilon<1`$ satisfies

```math
  \log M^*(n,\varepsilon)=nC+\sqrt{nV}\,\Phi^{-1}(\varepsilon)
                 +(1/2+\gamma)\log n + O_{W,\varepsilon}(1).         \tag{4}
```

Section 6 gives a positive rational example with 27 outputs and $`\beta>0`$.

**Theorem 2.** Fix any $`C,V>0`$. Among all channels satisfying (1)–(2) with these exact values and N outputs, the supremum of $`\beta`$ is

```math
       \frac{\varphi(1)}{3}
             \big(\log N-2\log\log N\big)+O_{C,V}(1)
                          \qquad (N\to\infty).                     \tag{5}
```

Two orbits of strictly positive rows suffice for the lower bound, for every sufficiently large N. This is an extremum of fixed-channel coefficients, not a uniform coding approximation for growing alphabets.

For comparison, [Wagner, Shende and Altuğ, Theorem 3](https://arxiv.org/pdf/1908.11428#page=6) preclude any improvement from feedback in the second-order rate for simple dispersion. [Tomamichel and Tan, Theorem 1](https://arxiv.org/pdf/1212.3689#page=5) give a general no-feedback upper bound with logarithmic coefficient $`1/2`$ at positive dispersion. We will prove both sides in our class. For the probabilistic background, the logarithmic order of the worst bounded martingale normal approximation is classical; see [Bolthausen](https://doi.org/10.1214/aop/1176993776) and [the discussion in Röllin, §1](https://arxiv.org/pdf/1710.09115#page=2). What we need is the **coefficient**, a policy realizing it, and control of the mass in unit intervals. We work with unit conditional variance at each step, not merely a restriction on total predictable variation.

### 2. Local tests of a martingale

Let $`S_i=X_1+\cdots+X_i,\ S_0=0`$, with the $`X_i`$ adapted to a filtration and

```math
   |X_i|\le B,\qquad \mathbb E_{i-1} X_i=0,\quad
                      \mathbb E_{i-1} X_i^2=1                       \tag{6}
```

almost surely. The bound B is fixed. Let $`G_t`$ denote both the centered Gaussian density of variance t and, in an expectation, a variable with this density, independent of the process. Use $`G_0`$ for a point mass at zero. Constants in this section can depend on B.

**Lemma 3.** For $`m\ge1`$,

```math
             \sup_z\Pr\{S_m\in[z,z+1]\}\le C_B/\sqrt m .           \tag{7}
```

If g is a bounded integrable continuous function of bounded variation with distributional second derivative a finite signed measure, then, uniformly over $`s\ge1`$ and real z,

```math
 \left|\mathbb E g((S_m-z)/s)-\mathbb E g((G_m-z)/s)\right|
                                  \le C_{B,g}/\sqrt m .             \tag{8}
```

For the proof write $`a_i(h)=\sup_z\Pr(S_i\in[z,z+h])`$, where $`h\ge1`$. For any absolutely continuous integrable function g with integrable derivative,

```math
       \mathbb E\sup_{|b|\le R}|g(S_i+b)|
        \le C(1+R/h)\,a_i(h)\,(h^{-1}\|g\|_1+\|g'\|_1).
```

Indeed the supremum on each interval of a partition of mesh h is at most the integral there of $`|g|/h+|g'|`$. Each enlarged interval meets at most $`C(1+R/h)`$ partition intervals and each partition interval receives at most that many charges.

For bounded H let $`H_v=H*G_v`$. For $`T\ge1`$ the difference
$`\mathbb E H_T(S_m)-H_{T+m}(0)`$
telescopes in $`i=1,\dots,m`$, with term

```math
      \mathbb E[H_v(S_{i-1}+X_i)-H_v(S_{i-1}+G_1)],
                     \qquad v=T+m-i .
```

Taylor expansion through order two cancels the terms by (6). Each remaining error is at most

```math
 C_B\min\left(\|H_v^{(3)}\|_\infty,\
           a_{i-1}(h)(h^{-1}\|H_v^{(3)}\|_1+\|H_v^{(4)}\|_1)\right). \tag{9}
```

Indeed apply the shifted estimate with $`R=B`$ for $`X_i`$, and with $`R=|G_1|`$ conditional on the independent Gaussian, integrating $`C(1+|G_1|)|G_1|^3`$. No independence of $`X_i`$ from its past is required.

To prove (7), take h a large fixed constant and prove inductively $`a_m(h)\le D h/\sqrt{m+1}`$, starting with time zero. Choose H the indicator of an interval of length h and $`T=h^2`$. On that interval $`H_T\ge c>0`$ absolutely. Gaussian scaling gives $`\|H_v^{(3)}\|_\infty\ll h v^{-2}`$,
$`\|H_v^{(3)}\|_1\ll h v^{-3/2}`$, $`\|H_v^{(4)}\|_1\ll h v^{-2}`$.
For $`m\ge h^2`$, the initial Gaussian value and the sum of (9) on the first and second halves give

```math
  a_m(h)\le C_B\left(\frac h{\sqrt m}+\frac h m+
              \frac{D h}{\sqrt m}\sum_{v\ge h^2}v^{-3/2}\right)
      \le C'_B \frac h{\sqrt{m+1}}(1+D/h).
```

Take h an integer greater than $`2C'_B`$, then D sufficiently large, using the trivial bound at smaller m. This proves (7).

Next use $`h=T=1`$, $`H(x)=g((x-z)/s)`$ as in (8). The first half in (9) costs $`O_{B,g}(1/\sqrt m)`$ since $`\|H_v^{(3)}\|_\infty\ll_g v^{-3/2}`$. For the second half use (7) and

```math
     \|H_v^{(j)}\|_1
        \ll_g \min(s v^{-j/2},s^{-1}v^{-(j-2)/2}),\qquad j=3,4.
```

The first estimate uses $`\|H\|_1=s\|g\|_1`$; the second puts two derivatives on H, whose second derivative as a measure has total variation $`s^{-1}\|g''\|_{\rm TV}`$. The sum in v is bounded independently of s by splitting at $`s^2`$. To remove the final smoothing, for any shift b use

```math
   \mathbb E|H(S_m+b)-H(S_m)|
            \le (1+|b|)\,a_m(1)\,\operatorname{Var}_{\rm tot}(g).
```

Integrate the variation measure over the interval between the two arguments and use (7). The same argument applies to $`G_m`$; average over an independent unit Gaussian shift on both sides. This proves (8).

### 3. The exact logarithmic term for a controlled sum

Write $`\lambda_i=\mathbb E_{i-1} X_i^3`$, and assume
$`\lambda_-\le\lambda_i\le\lambda_+`$
with deterministic endpoints in $`[-B^3,B^3]`$. Put

```math
    h(u)=(u^2-1)\varphi(u),\qquad
    g(u)=\max(\lambda_- h(u),\lambda_+ h(u)),\qquad
    b_*=\frac{\varphi(1)}3(\lambda_+-\lambda_-).
```

Use the sign choice

```math
      \lambda_i=
      \begin{cases}
        \lambda_+,&|x+S_{i-1}|\ge\sqrt{n-i+1},\\
        \lambda_-,&|x+S_{i-1}|<\sqrt{n-i+1}.
      \end{cases}                                                  \tag{10}
```

The position x is a fixed real number, not an input letter here.

**Proposition 4.** Under (6), uniformly in x,

```math
   \Pr\{x+S_n\ge0\}
       \le \Phi\!\left(\frac{x+b_*\log n}{\sqrt n}\right)+O_B(n^{-1/2}).
                                                                    \tag{11}
```

Equality up to this error holds under (10). If the conditional third moments $`\lambda_i`$ are deterministic, not necessarily equal, then the probability equals $`\Phi(x/\sqrt n)+O_B(n^{-1/2})`$.

To see this, take $`H(s)={\bf1}_{x+s\ge0}`$ and $`T=1`$ in the telescoping argument. Removing the unit Gaussian at the end costs $`O_B(1/\sqrt n)`$ by (7), and the initial value $`\Phi(x/\sqrt{n+1})`$ differs from $`\Phi(x/\sqrt n)`$ by $`O(1/n)`$. Taylor expansion now through order three gives, with $`t=n-i+1`$,

```math
 \Pr\{x+S_n\ge0\}
   =\Phi(x/\sqrt n)+
       \sum_{i=1}^n\frac{\mathbb E[\lambda_i h((x+S_{i-1})/\sqrt t)]}
                            {6 t^{3/2}}
                         +O_B(n^{-1/2}).                           \tag{12}
```

Indeed $`H_t(s)=\Phi((x+s)/\sqrt t)`$. The fourth-order error has the bound (9) with derivative indices 4 and 5 instead of 3 and 4, by the same proof. Its first-half sum is $`O_B(1/n)`$ by the $`O(t^{-2})`$ supremum of the fourth derivative. In the second half its integral norms are $`O(t^{-3/2})`$, so (7) gives the asserted error.

In (12) use g instead of the product with $`\lambda_i`$ for an upper bound; this is exact under (10). Both g and h satisfy (8), including the finite jumps of the first derivative of g at $`\pm1`$. The terms for $`t>n/2`$ have total absolute value $`O_B(n^{-1/2})`$. For $`t\le n/2`$, with $`m=i-1=n-t`$, (8) gives

```math
  \mathbb E g((x+S_m)/\sqrt t)
     =\sqrt{t/n}\,\varphi(x/\sqrt n)\int_{\mathbb R}g(u)\,du
                  +O_B(t/n+1/\sqrt n).                            \tag{13}
```

Indeed in the Gaussian integral the factor is
$`\sqrt{t/m}\,\varphi((\sqrt t\,u-x)/\sqrt m)`$.
The density and its derivative are bounded, as is $`w\varphi'(w)`$, and $`\int(1+|u|)|g(u)|\,du`$ is bounded in terms of B. These give the error $`O_B(t/n)`$, uniformly in x. The errors of (13) summed with $`t^{-3/2}`$ are $`O_B(n^{-1/2})`$.

Now $`\int h=0`$ and $`\int h_+=2\varphi(1)`$, by integrating the derivative of $`-u\varphi(u)`$. Hence $`\int g=6b_*`$. The main sum in (12) is therefore bounded above by

```math
                  \frac{b_*}{\sqrt n}\varphi(x/\sqrt n)\log n
                         +O_B(n^{-1/2}),
```

with matching lower bound under (10). Moving this term into the argument of $`\Phi`$ costs $`O_B(\log^2 n/n)=O_B(n^{-1/2})`$. For deterministic $`\lambda_i`$, use h directly in (13) before multiplying by $`\lambda_i`$; the vanishing integral gives the final assertion.

There is a purely probabilistic consequence. For $`B\ge1`$ the supremum over all laws satisfying (6) of the Kolmogorov distance of $`S_n/\sqrt n`$ from the standard normal equals

```math
     \frac{2\varphi(0)\varphi(1)}3(B-B^{-1})
                  \frac{\log n}{\sqrt n}+O_B(n^{-1/2}).             \tag{14}
```

In fact $`|\lambda_i|\le B-B^{-1}`$ by taking conditional expectations of
$`(B-X_i)(X_i+B^{-1})^2\ge0`$
and its reflected version. The two centered laws on $`\{B,-B^{-1}\}`$ and $`\{-B,B^{-1}\}`$ have second moment one and attain the endpoints. Use (11) in both directions by reflection, with (7) controlling atoms, and use (10) at $`x=0`$ for the lower bound.

### 4. Converse and true-message tails

For a deterministic code let

```math
    Z_j(y^n)=\sum_{i=1}^n \iota(x_i(j,y^{i-1}),y_i)
```

be the log likelihood of the output string under message j relative to $`Q^{\otimes n}`$, writing $`-\infty`$ for impossible transitions. Use

```math
            \tau=\log(M/d)-\tfrac12\log n,\qquad
            x=(nC-\tau)/\sqrt V.
```

For a true message j, the probability of success with $`Z_j<\tau`$, averaged over j, is at most $`d e^\tau/M=1/\sqrt n`$: sum at each string over its list and integrate under $`Q^{\otimes n}`$.

With j fixed, the centered information increments divided by $`\sqrt V`$ satisfy (6) under the true channel, taking B large enough depending on W. Their conditional third moments are in $`[k_-/V^{3/2},k_+/V^{3/2}]`$, and are deterministic without feedback. The event $`Z_j\ge\tau`$ is precisely $`x+S_n\ge0`$. Thus Proposition 4 gives the upper bounds in (3), since $`\sqrt V b_*=\beta`$. A randomized code cannot improve the average converse, by conditioning on its random tapes, and minimum success cannot exceed average success.

Moreover, on any deterministic feedback tree choosing a row from the support of the indicated $`P_\pm`$ by (10) at every reachable node, the probability of $`Z_j\ge\tau`$ is the right side of (3) up to the given error. This holds for **each** such tree, not just after averaging trees. For no feedback it holds with $`\gamma=0`$ for every fixed symbol string.

### 5. Competition costs only a constant in log size

Generate **2M** independent encoding trees. At each node draw an input according to the law specified by (10), with a fresh draw conditional on the ancestor symbols; for an impossible prefix use either law. The threshold $`\tau`$ is still the one for M. Without feedback, instead generate 2M independent strings, each with independent letters of law $`P_-`$. Decode by the d highest scores, breaking ties by fixed order.

Fix an output string $`y^n`$ and any competing message. Under the distribution on its tree (or string), write Z for its score at that output. Tilt this distribution by $`e^Z`$. This is a probability law: at each step along the fixed branch the new factor has conditional expectation one because both input laws induce Q. More precisely, under the tilt the conditional distribution of the letter at that step is

```math
                 P_\pm(x)\frac{W_x(y_i)}{Q(y_i)}.
```

The sign is determined by the preceding letters and the fixed branch; subsequent factors integrate to one even though their signs can depend on this letter. Zero factors have zero tilted mass. Consequently under the tilt the centered and normalized increments satisfy (6) by (2), for **every** fixed string. By (7), every unit interval of Z has tilted probability $`O_W(n^{-1/2})`$. Dividing out the tilt on successive unit intervals gives for any real l

```math
               \Pr_{\rm trees}\{Z\ge l\}
                         \le C_W e^{-l}/\sqrt n .                  \tag{15}
```

For any message, condition on its true tree and observed output. If its true score is $`l\ge\tau`$, the probability over the other trees of at least d competitors scoring at least l is at most

```math
             \frac{2M}{d} C_W e^{-l}/\sqrt n=2 C_W e^{-(l-\tau)} .
```

The true score also assigns probability $`O_W(n^{-1/2})`$ to every unit interval, by (1) and (7) for the true tree. Integrating on the intervals starting at $`\tau,\tau+1,\ldots`$ shows that the joint cost of being above threshold but losing a list position is $`O_W(n^{-1/2})`$, averaged over the random construction.

Fix trees with average such cost no larger than this bound. At least M of the 2M messages then have individual such cost at most twice that bound. Keep M of them. Deleting competitors with ties still broken by the original order never harms the retained messages. Their individual threshold probabilities have the lower bounds from §4 regardless of the realization fixed. This proves (3) even for minimum success. Inversion at any fixed level strictly between zero and one has bounded derivative in a neighborhood of that level; bracketing log size with sufficiently large constant shifts proves (4).

### 6. An exact example

Use 27 output positions and the cyclic shifts of two rows. Each entry is $`2^{-j}/6`$; the multiplicities for $`j=0,1,2,3,4`$ respectively are

```math
                 (1,0,18,0,8),\qquad (0,7,0,20,0).
```

Thus both rows are strictly positive probability vectors. Under a draw from either row the random index j has first moment $`11/6`$, second moment $`13/3`$ and variance $`35/36`$. The third moments are $`68/6`$ and $`71/6`$. One way to generate the example is to use the coefficient difference of the two lists, the coefficients of $`(z-1)(2z-1)^3`$. The root at 1 equalizes the row lengths, and the triple root at $`1/2`$ matches the normalization and two moments.

With Q uniform, $`\iota=\log(27/6)-j\log 2`$, so

```math
    C=\log(27/6)-(11/6)\log 2,\qquad
    V=(35/36)(\log 2)^2,\qquad
    k_+-k_-=(\log 2)^3/2 .
```

The law selecting a uniformly random shift within each orbit satisfies (2): given a particular output the index j has probabilities proportional to the multiplicities times $`2^{-j}`$. Hence the ratio of optimal code sizes with and without feedback is bounded above and below by positive constant multiples of

```math
                  n^{\,6(\log 2)\varphi(1)/35}
```

at any fixed error strictly between zero and one, for either error criterion. This is not a dispersion gain.

### 7. How large can the exponent be?

We prove (5), first the upper bound. Write $`L_y=-\log Q(y)`$ and $`U=\iota-C`$. For any positive transition with $`U>0`$, the row variance bound gives $`W_x(y)U^2\le V`$, hence

```math
        U+2\log U\le L_y-C+\log V .
```

Consequently for a constant depending only on C and V,

```math
              U_+\le L_y-2\log(1+L_y)+C_{C,V} .                    \tag{16}
```

Indeed when $`U\ge(1+L_y)/2`$ use the logarithm inequality, and on the complement increase the constant to cover the bounded maximum of $`(1+L_y)/2-L_y+2\log(1+L_y)`$. Ensure the right side is nonnegative everywhere.

Under $`P_+ W`$, (2) and (16) give

```math
       k_+\le V\left(\mathbb E_Q L_y
                       -2\mathbb E_Q\log(1+L_y)+C_{C,V}\right).
```

Let $`\theta=Q\{L_y<\frac12\log N\}`$. This set has size at most $`\sqrt N`$, so the entropy chain rule gives
$`\mathbb E_Q L_y\le\log N-\theta(\log N)/2+\log 2`$.
Also $`\mathbb E_Q\log(1+L_y)\ge(1-\theta)\log(1+\frac12\log N)`$.
Together these give $`k_+\le V(\log N-2\log\log N)+O_{C,V}(1)`$. On the other hand under any row
$`\Pr_x\{U<-t\}\le e^{C-t}`$
by summing $`W_x(y)\le e^{C-t}Q(y)`$ over the event. Thus $`k_-\ge-O_C(1)`$, proving the desired bound.

For the lower bound we give a construction at two scales on the same N positions, with the same exact C and V. For a positive integer h let

```math
 H=\log(N/h),\qquad c=4V+1,\qquad
 m=\left\lfloor(N/2)e^{-C+c/H}\right\rfloor,\quad b=N-2m-h .
```

Take H sufficiently large in terms of C and V, so $`b\gg_C N`$ and $`m\gg_C N`$. The row will allocate its mass uniformly within each of four groups:

```math
 \begin{array}{c|cccc}
  \text{size}& h&m&m&b\\
  \text{mass}&\alpha&(1-\alpha-\rho)(1+x)/2&
                     (1-\alpha-\rho)(1-x)/2&\rho
 \end{array}
 \qquad
 \rho=H^{-4},\quad \frac{V}{2H^2}\le\alpha\le\frac{2V}{H^2}.        \tag{17}
```

Here x denotes the imbalance of the two middle groups. With Q uniform the mean information at $`x=0`$ is

```math
 \begin{split}
  &\alpha(H+\log\alpha)
       +(1-\alpha-\rho)\left(\log(N/(2m))+\log(1-\alpha-\rho)\right)
       +\rho\log(N\rho/b)\\
  &\hspace{15mm}=C+(\alpha H^2-c)/H+O_{C,V}(\log H/H^2).
 \end{split}
```

The rounding loss is $`O_C(1/N)`$, and $`N\ge e^H`$. The mean falls short of C by order $`1/H`$, uniformly in $`\alpha`$. Moving x up from zero increases it by

```math
   (1-\alpha-\rho)
           ((1+x)\log(1+x)+(1-x)\log(1-x))/2 .
```

This function is strictly increasing for $`0<x<1`$ and comparable to $`x^2`$ near zero. There is therefore a continuous choice $`x=x(\alpha)=O_{C,V}(H^{-1/2})`$ giving mean exactly C.

The centered information on the first group is $`H+\log\alpha-C`$; in the two middle groups it is $`O_{C,V}(H^{-1/2})`$, and in the last group $`O_{C,V}(\log H)`$. Thus the variance is

```math
    \alpha(H+\log\alpha-C)^2+O_{C,V}(1/H)
                          =\alpha H^2+O_{C,V}(\log H/H).
```

At the two endpoints of the interval in (17) this brackets V for large H. By continuity choose $`\alpha`$ giving variance **exactly** V. The first group now supplies $`V+O_{C,V}(1/H)`$ of the variance. The third centered moment is therefore

```math
                V(H-2\log H)+O_{C,V}(1).                           \tag{18}
```

For the first row take $`h=1`$. For the second take $`h=\lfloor N e^{-H_0}\rfloor`$, with $`H_0`$ fixed sufficiently large in terms of C and V. For large N the second H lies between $`H_0`$ and $`H_0+1`$; all estimates above hold and its third centered moment is bounded in terms of C,V. With both orbits of cyclic shifts (1)–(2) hold, and (18) gives the lower bound in (5). Thus, even after fixing both first-order and second-order coding parameters, the feedback gain in (4) is not determined or bounded by them.
