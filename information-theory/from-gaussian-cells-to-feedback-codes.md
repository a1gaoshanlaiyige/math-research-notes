# From Gaussian cells to feedback codes
## A finite experiment for the logarithmic term, including unequal row variances

*Research draft. Fixed blocklength, no input constraint, finite discrete memoryless channel, noiseless feedback of past outputs. Deterministic encoding and list decoding. No external review or priority claim.*

> **导读**　先在一个固定长度的高斯实验里选策略，再把它复制到信道编码的许多时间尺度上。每次可以通过改变输入略微改变信息量的方差。收益要扣掉一项代价：只看输出的人能认出这个策略到什么程度？这里证明一个可直接使用的下界，允许各个输入字母的方差不同，也允许随机树定下来以后按最坏消息计错。

### 1. The Gaussian experiment and what it buys

Use natural logarithms. Write $`W_x`$ for the rows of the channel. Suppose **all inputs are available**: there is a capacity-achieving input distribution $`P_*`$ positive on every input. Remove impossible outputs. Write $`Q=P_*W>0`$, let C be capacity and put

```math
 I(x,y)=\log(W_x(y)/Q(y)),\qquad
 \mathcal P=\{P\text{ an input law}:PW=Q\}.
```

Use positive transitions only. Under each row $`E_x I=C`$ by the directional derivatives at $`P_*`$; mutual information is $`C-D(PW\Vert Q)`$ for any input law P, so $`\mathcal P`$ is exactly the set of capacity achievers. Assume

```math
 \sum_xP(x)E_x(I-C)^2=V>0\quad(P\in\mathcal P).
```

Set

```math
 U=(I-C)/\sqrt V,\qquad v_x=E_x U^2,\qquad
 w_x=\sqrt V\, E_x U^3/6 .
```

Require nonsingularity: some column contains two distinct positive entries.

In the centered functions in $`L^2(Q)`$, let F be a vector of orthonormal basis functions of the space with **zero mean in each row**. Denote its orthogonal complement within the centered functions by $`\mathcal G`$. Write $`E_P`$ for the joint experiment with law $`P(x)W_x(y)`$.

There is a unique $`\lambda\in\mathcal G`$ with

```math
 E_x\lambda(Y)=v_x-1,\qquad
 \theta=\tfrac12\sqrt V\,\|\lambda\|_{L^2(Q)} .
```

Indeed a signed input vector annihilating W has sum zero and one can perturb $`P_*`$ in both signs along it. Hence it annihilates $`v-1`$. Any solution is centered by averaging at $`P_*`$, and we can project out F. Assume $`\theta>0`$, i.e. the row variances are unequal. Use an orthonormal basis of the centered output functions, written $`D=(F,G_1,\ldots,G_k)`$, with the G's spanning $`\mathcal G`$ and $`G_1=L=\lambda/\|\lambda\|_2`$. Write $`\gamma,\Phi,\varphi`$ for standard normal law, distribution function and density.

We will use the following experiment, with a deterministic finite grid in log time of total length S. Start with $`X\sim\gamma`$. Each cell has length $`h>0`$, and

```math
                  a_0=e^{-h/2},\qquad \eta=\sqrt{1-e^{-h}} .
```

At its start select an input distribution $`P\in\mathcal P`$, with every input mass bounded below by a fixed positive constant, and a drift vector v supported on the G coordinates. In this experiment v denotes a drift, **not** the vector of row variances. The decisions are bounded continuous functions of current and earlier scores and earlier observed vectors. Put

```math
 c=c(P)=E_P[U D(Y)],\qquad |c|<1 .
```

The inequality is uniform on these laws: projection on the centered output functions has squared norm $`|c|^2`$, and equality to one would force U to be determined by the output, contrary to nonsingularity. Under the base law, draw a standard normal Z and an independent centered normal vector A of covariance $`{\rm Id}-cc^{\mathsf t}`$, conditionally at each step. Set

```math
               X'=(X+\eta Z)/a_0,\qquad Y=\eta v+cZ+A .
```

Here Y is the cell output vector. Weight by the bridge ratio $`\varphi(X')/(a_0\varphi(X))`$, of conditional mean one. The resulting transition, with a fresh standard normal Z in the new formula, is

```math
          X'=a_0 X+\eta Z,\qquad
          Y=\eta(v-cX)+a_0 cZ+A .                                   \tag{1}
```

Indeed complete the square in the old Z. The initial distribution is unchanged, and every new X has standard normal marginal. Define the reward and price

```math
 \mathcal R= \sum_{\rm cells}\eta^2\,\widehat E
                  \{(Pw)(X^2-1)-\theta X v_1\},\qquad
 \mathcal K= D\big(\operatorname{law}_{\rm bridge}(X_{\rm initial},Y_{\rm all})
                   \ \Vert\ \gamma\times{\rm independent\ standard\ normals}\big),
                                                                    \tag{2}
```

where $`v_1`$ is the first G component. The hat denotes bridge expectation, and the displayed D for two laws is relative entropy. The price includes revealing the **initial score**, not the later scores.

**Theorem 1.** Let $`M^*`$ denote the largest number of messages transmissible in n slots at maximal error at most $`\varepsilon`$ with lists of size at most d. For every fixed experiment as above,

```math
 \liminf_{n\to\infty}
 \frac{\log(M^*/d)-nC-\sqrt{nV}\Phi^{-1}(\varepsilon)-\tfrac12\log n}
      {\log n}
 \ \ge\ \frac{\mathcal R-\mathcal K}{S} .                            \tag{3}
```

The bound holds along arbitrary sequences of positive integers d and errors in a compact subinterval of $`(0,1)`$. In particular it also holds for average error. The theorem makes no assertion here that a particular experiment is optimal.

### 2. Regular histories and smoothing

Let

```math
 J=\log n,\quad N=\lceil J^{120}\rceil,\quad
 Z_i=\sum_{j\le i} I(x_j,y_j),\quad
 R_i=s+\sum_{j\le i} U(x_j,y_j),\quad s=(nC-\tau)/\sqrt V .
```

Thus $`\sqrt V R_n=Z_n-\tau`$. Write

```math
 z_r=R_{n-r}/\sqrt r,\qquad H_r=\sqrt{n/r}\,\varphi(z_r).
```

Subscripts r on z and H count **remaining** slots. We use bounded $`s/\sqrt n`$. At a step let P be the conditional law of the input before seeing the new output; a specified row corresponds to a point mass. The initial information may include the true message. Require for now that, pathwise, on every consecutive interval A of the steps in use,

```math
                 \left|\sum_{i\in A}(P_i W-Q)\right|
                        \le C_1\sqrt{|A|J}.                         \tag{4}
```

All fixed constants may depend on the channel and on fixed policies or bounds, not on n. In particular the conditional variances $`P_i v`$ have discrepancies from one satisfying (4), up to a constant.

**Lemma 2.** On any l such steps, also conditionally on the history at their start, the sum of U has masses on intervals of length b at most
$`C_2(b+J^5)/\sqrt l`$, and its Kolmogorov distance to $`N(0,l)`$ is $`O(J^5/\sqrt l)`$.

**Proof.** Put $`t_0=J^{10}`$; use the supremum D of 1 and all interval mass ratios to $`(b+\sqrt{t_0})/\sqrt l`$ for lengths up to n, all the indicated histories and processes with the fixed bound. This is finite. Smooth the distribution function at an arbitrary threshold by an independent normal of variance $`t_0`$. Compare to the smoothed normal by telescoping
$`f(t,x)=\Phi(x/\sqrt t)`$, with x the signed distance to the threshold and t decreasing from $`l+t_0`$ to $`t_0`$. The one-step conditional change is

```math
 (P_i v-1)f_{xx}/2+O(t^{-3/2}e^{-c x^2/t}).
```

This follows by Taylor expansion, using $`f_t=f_{xx}/2`$, bounded centered increments and the Gaussian derivative bounds. Here and below t and x in one-step formulas are before the step. The average of the exponential is $`O(D\sqrt{t/l})`$: for $`t\ge l/2`$ use the supremum, otherwise sum intervals of length $`\sqrt t`$ after at least $`l/2`$ steps.

For $`t\asymp T`$ on a dyadic band, sum the displayed main term by parts, restarting the partial sums of $`P_i v-1`$ on each band. These sums are bounded by $`O(\sqrt{TJ})`$. The end value of $`f_{xx}`$ costs $`O(T^{-1}e^{-cx^2/T})`$; the conditional mean change of $`f_{xx}`$ costs $`O(T^{-2}e^{-cx^2/T})`$ by centering. The multiplying partial sum through the current variance is known before the step, so this last bound is applicable. Each band therefore costs $`O(D\sqrt J/\sqrt l)`$, and total smoothed error is $`O(D J^{3/2}/\sqrt l)`$. An interval enlarged by $`\sqrt{t_0}`$ on both sides retains at least a fixed fraction of the original mass after smoothing. Applying the error bound at its endpoints gives
$`D\le C_2+C_2 D J^{3/2}/\sqrt{t_0}`$ for an absolute-in-n constant. This bounds D. The error of removing the smoothing is now $`O(J^5/\sqrt l)`$ by integrating interval bounds over the shift, for either law. This proves the lemma. $`\square`$

In particular, for $`N\le r\le n`$,

```math
 E\left[\sqrt{n/r}\,e^{-c z_r^2}\right]=O_c(1),\quad
 E H_r=\varphi(s/\sqrt n)+O(J^5/\sqrt r).                           \tag{5}
```

To see the second assertion for $`r\le n/2`$, use the Kolmogorov bound on $`n-r`$ steps and bounded variation of the test; Gaussian convolution gives the answer. For $`r>n/2`$ one may use a direct Taylor telescoping with $`H`$: the variance discrepancy term is handled by the same summation by parts as in Lemma 2, giving $`O(\sqrt{J/n})`$ in this range. In fact we need the second assertion only for $`r\le n/2`$. For any continuous function h of polynomial growth,

```math
 \sum_{r=N+1}^n E[H_r h(z_r)]/r
 =J\varphi(s/\sqrt n)\int h\,d\gamma+o(J),                          \tag{6}
```

where $`\gamma`$ is standard normal law. Indeed first take a smooth compactly supported h. For $`r/n\to0`$, multiplying the normal proxy density by $`H_r`$ gives the factor $`\varphi(s/\sqrt n)`$ times a normal distribution of mean $`\sqrt r\,s/n`$ and variance $`1-r/n`$; the replacement error is $`O_h(J^5/\sqrt r)`$. Earlier terms $`r\ge\alpha n`$ cost $`O_\alpha(1)`$, and cutoffs can be removed uniformly by the first bound in (5).

We record two local estimates. With r slots left, $`H=H_r,\ z=z_r`$, let $`\Delta`$ mean the next value minus the current one and $`E_i`$ conditional expectation before this step i. Then

```math
 \begin{split}
 \sqrt{nV}\,E_i\Delta\Phi(z)
  &= H\left\{-\frac{\sqrt V z(P_i v-1)}{2\sqrt r}
            +\frac{(P_i w)(z^2-1)}r\right\}+O(B_r),\\
 E_i\Delta H&=H(z^2-1)(P_i v-1)/(2r)+O(B_r),\\
 B_r &=\sqrt{n/r}\,e^{-c z^2}r^{-3/2}.                              \tag{7}
 \end{split}
```

Here $`P_i v`$ denotes the normalized conditional variance. Expand in the bounded score step and the time step $`-1`$; the mixed term linear in the score step has conditional expectation zero. The heat equation cancels the variance-one term. Retain three space derivatives in the first line and two in the second. The next derivatives are bounded by a constant times the corresponding power of $`r^{-1/2}`$ times $`e^{-cz^2}`$, counting one time derivative as two space derivatives, also after a bounded step. This gives the stated errors.

Second, for a sum of l independent U's with input law $`P_*`$, divided by $`\sqrt l`$, the CDF error at z is at most $`C e^{-c z^2}/\sqrt l`$, for either endpoint convention. For $`|z|>l^{1/10}`$ this follows from bounded-variable concentration; otherwise we have the sharper bound $`C(1+|z|^3)e^{-z^2/2}/\sqrt l`$.
To see this, use the smaller tail and reverse signs as necessary. At a threshold $`z\ge0`$ tilt the normalized sum by z. Its log moment generating function at z is $`z^2/2+O(z^3/\sqrt l)`$, its tilted mean and variance are $`z+O(z^2/\sqrt l)`$ and $`1+O(z/\sqrt l)`$. These follow by bounded summand Taylor estimates. Berry–Esseen gives $`O(1/\sqrt l)`$ Kolmogorov error under the tilt. For the integral of $`e^{-z(x-z)}{\bf1}_{x\ge z}`$, use bounded variation and comparison with the tilted standard normal; multiply by the exponential factor. This proves the bound, as $`z^3/\sqrt l=o(1)`$ in this range.

### 3. Implementing the experiment on many scales

Fix a bounded continuous policy of §1, and a tolerance $`\epsilon'>0`$. The experiment will be restarted on many blocks, each of log length S. In particular all constants of this policy are fixed **before** n grows. We prove the following two estimates for the ensemble of trees constructed below:

```math
 \begin{split}
 \Pr(Z_n\ge\tau)
 &=\Phi(s/\sqrt n)+
     \frac{\varphi(s/\sqrt n)}{\sqrt{nV}}\,\frac{\mathcal R}{S}J
           +o(J/\sqrt n),\\
 \Pi\{\log L>(\mathcal K/S+\epsilon')J\}&\longrightarrow 0 .          \tag{8}
 \end{split}
```

Here $`\tau`$ can now be any threshold with bounded $`s/\sqrt n`$; $`\Pi`$ is a bridge on the ensemble up to the final iid part, and L is its density on observed outputs alone against product Q, both specified below. The two lines count the change in successful threshold crossings and the output penalty in competition, respectively.

Start with $`l_0=\lceil A_0 J\rceil`$ slots of independent inputs from $`P_*`$, with $`A_0`$ a fixed large constant chosen in §4. Use block boundaries at remaining counts

```math
 r_j=\lfloor (n-l_0)e^{-j S}\rfloor,\qquad
 0\le j\le M_0=\left\lfloor S^{-1}\log((n-l_0)/N)\right\rfloor,
 \qquad N'=r_{M_0}\asymp_S N .
```

Within a block round the intermediate boundaries in just the same way with the corresponding elapsed log time. Finish with $`N'`$ slots of independent $`P_*`$ inputs. When a block starts, reset the policy with starting score $`X=z_{r_j}`$. A cell with b remaining at its start has $`\eta^2 b+O(1)`$ slots. Feed back as its observed vector the sum of $`D(y_i)`$ on these slots divided by $`\eta\sqrt b`$, and use the actual z at the next boundary as new score.

For a G-supported vector v there is a fixed linear choice of signed input vector $`D_*(v)`$ of mass zero with

```math
                  D_*(v) W/Q=v\cdot D
```

coordinatewise in the output. Indeed the span of the likelihood rows $`W_x/Q`$ is the orthogonal complement of the zero-row-mean functions, and centering imposes zero mass. With the chosen P and v at each cell start, draw independently at every slot of that cell with law

```math
                      P+b^{-1/2}D_*(v).                              \tag{9}
```

This is positive for large n, since P has uniformly positive masses and v is bounded. It induces output law $`Q(1+b^{-1/2}v\cdot D)`$, keeps the conditional score mean zero, and gives normalized conditional score variance
$`1+2\theta v_1/\sqrt{bV}`$.
All draws can be generated in advance for every branch of a random deterministic encoding tree, using independent fresh coins at different nodes. Use any bounded dummy score increments on paths of zero likelihood; they never enter the true experiment.

For the ensemble law we reveal the draws only as used, with the current input not yet known in the history before its slot. The conditional law therefore satisfies (4), since the drift is bounded by $`C/\sqrt r`$ with r remaining, and this bound sums to $`O(\sqrt l)`$ over any l slots. We may also condition on an arbitrary fixed realization of the initial $`l_0`$ visited inputs and outputs of positive likelihood and continue the ensemble. All assertions about the **first** line of (8) on that continuation will use $`n-l_0`$ in place of n and $`s+\sum_{i\le l_0} U_i`$ as the new s, leaving J unchanged. These estimates hold uniformly: the conditional experiment has exactly the displayed blocks and the shifted start is bounded in normalized units. We spell out the arguments for the unconditioned ensemble.

**Bridge and starting laws.** By Taylor on H as in (7), (5), and the conditional variance formula in (9),

```math
 E\big|E[H_{N'}\mid\mathcal F_{n-r}]-H_r\big|\le C/\sqrt{N'}
       \qquad(N'\le r\le n).                                        \tag{10}
```

Indeed the expected absolute conditional change costs $`O(r^{-3/2})`$. Let
$`A_n=E H_{N'}=\varphi(s/\sqrt n)+O(1/\sqrt{N'})`$
and $`d\Pi=H_{N'}\,dP_{\rm true}/A_n`$ on this ensemble through $`n-N'`$.

The starting scores $`X_j=z_{r_j}`$ for $`j\to\infty`$ have limit law $`\gamma`$ under $`\Pi`$. Their empirical average against any bounded continuous function converges to its $`\gamma`$ integral in $`\Pi`$-probability. For the first assertion, use (10) at the start, then the normal proxy of Lemma 2 as in (6). For two late starts r and $`r'`$ with $`r'/r\to0`$, apply (10) at the later start. On a compact set of the earlier position, evaluate the conditional expectation of a smooth compactly supported later test times $`H_{r'}/H_r`$. Lemma 2 gives error $`O(J^5/\sqrt{r'})`$, since $`r-r'\ge r/2`$ eventually. The normal answer is the test integrated against a normal with mean $`\sqrt{r'/r}\,z_r`$ and variance $`1-r'/r`$. Changing the early weight back to $`\Pi`$ by (10) gives asymptotic independence. Smooth cutoffs suffice by the first assertion. Almost all ordered pairs of distinct starts are late with the ratio of the smaller remaining count to the larger tending to zero, in the sense that any fixed initial and fixed near-diagonal strips have negligible proportion. The empirical conclusion follows by the second moment method.

In one cell, normalized to its b starting slots, the base score and output sums divided by $`\eta\sqrt b`$ converge jointly to $`(Z,v\eta+c Z+A)`$ from §1; the score at its end tends to $`(X+\eta Z)/a_0`$. This follows by the iid bounded-array central limit theorem: the limiting covariance rates before adding drift are one, identity and c. Continuous decisions allow induction over a block. The convergence holds along every convergent sequence of finite starting scores; multiplication by $`H_{\rm end}/H_{\rm start}`$, bounded on compact sets of the start, gives the corresponding bridge limit (1). The same argument permits any one inserted observation of the score within a cell, at elapsed log time t tending to a value in $`[0,h]`$. Split the cell into two independent parts conditional on the decision; a vanishing fraction contributes zero to the normalized sums in mean square. With the tilt, the intervening score conditional on the cell's starting history tends to a normal with mean $`e^{-t/2}X`$ and variance $`1-e^{-t}`$, by Gaussian convolution. The use of (10) to pass from one block's tilt to $`\Pi`$ for a bounded test with compact starting cutoff is valid at cost $`O(1/\sqrt{N'})`$: apply it at the end and then at the start multiplying by the bounded conditional expectation with the block ratio.

**Reward.** For $`r>N'`$, in a cell with b starting slots, the first line of (7) now gives the terms in $`H_r/r`$

```math
               (Pw)(z_r^2-1)-\theta z_r v_1\sqrt{r/b},              \tag{11}
```

up to summed $`o(1)`$, since the third moment in (9) changes by $`O(1/\sqrt b)`$. For the preamble the whole sum costs $`O(l_0/n)`$. On the last $`N'`$ slots replace the true terminal threshold by $`\Phi(z_{N'})`$ at cost $`O(1/\sqrt n)`$ in probability. Indeed the iid normalized score there has unit variance. Its CDF error at x, including either endpoint convention, is at most $`C e^{-c x^2}/\sqrt{N'}`$: up to $`|x|\le (N')^{1/10}`$ use the tilt calculation in §2, also valid for atoms by bounded variation, and beyond that use concentration. Apply (5).

For (11) replace H by the bridge via (10), first with bounded score cutoffs; the tails in the H integrals vanish uniformly by (5). Late blocks converge in their expected contributions divided by $`A_n`$ to (2). More explicitly, for cutoffs use the starting law, the inserted observation just proved and Riemann sums with step $`1/r`$ in log time. Remove the starting cutoff by tightness and the score cutoff by the indicated tail bounds and normal moments. This is valid along any sequence of late blocks. Conditional on X at a cell start the bridge expectations of $`z_r^2-1`$ and of $`z_r\sqrt{r/b}`$ tend respectively to

```math
                  e^{-t}(X^2-1),\qquad e^{-t}X .
```

Thus the integral gives **exactly** the factor $`1-e^{-h}=\eta^2`$ in (2), also for a cell with constant decisions. Since $`M_0/J\to1/S`$, this proves the first line of (8). The independent initial slots also allow the same derivation on the conditional continuations described above.

**Observed density on a block.** For each block starting at x, let $`l_j(y\mid x)`$ be the density against product Q of its outputs including the weight $`H_{\rm end}/H_{\rm start}`$. This need not integrate to one at finite n. Under product Q it converges in distribution, along $`x\to x_0`$ finite, to the Gaussian block density conditional on $`x_0`$ for (1), against independent standard normal increments. On compact starts it has uniformly bounded moments of every fixed positive order.

Here are details of this stronger claim. For a fixed cell output string, given the decisions, use as density factor and conditional input laws

```math
 \prod_i (1+b^{-1/2} v\cdot D(y_i)),\qquad
 \frac{(P(x')+b^{-1/2}D_*(v)(x')) W_{x'}(y_i)}
      {Q(y_i)(1+b^{-1/2}v\cdot D(y_i))}.                            \tag{12}
```

Use independent conditional draws within the current cell and average the product of all factors and the final H ratio using this recursion. This computes $`l_j`$ by expansion; the draws do not purport to use future output conditioning. In a sequence of reference cell strings with frequencies tending to Q and normalized D sums tending to y, the density factor tends to
$`\exp(\eta v\cdot y-\eta^2 |v|^2/2)`$.
The conditional normalized U sum tends to a normal of mean $`c\cdot(y-\eta v)`$ and variance $`1-|c|^2`$. Indeed the leading conditional mean at an output is $`c\cdot D(y_i)`$ by completeness of D and centering. The correction multiplied by $`\sqrt b`$ has Q average $`-c\cdot v`$: the numerator perturbation has zero average since U is row-centered. Averaged conditional variances at leading order give $`1-|c|^2`$ by variance decomposition. Independence, bounded summands and the positive residual give the conditional normal assertion. All these statements hold along converging decisions.

Induct over the finite cells, then include the endpoint weight. This is the Gaussian conditional computation under the base law followed by its bridge density. The product is bounded by

```math
                 C_S \exp\left(x^2/2+C_S\sum_{\rm cells}|Y|\right), \tag{13}
```

using for Y the normalized observed D vector on the cell. Reference frequencies tend to Q and the normalized vectors tend jointly to independent standard normals, with uniform subgaussian tails. One may couple these finite-dimensional summaries to converge almost surely and apply the preceding conditional argument. This proves the density claim and continuity of the limiting clipped entropy integrals in the starting score.

**From blocks to the early output.** Write $`l_j=l_j(Y_{\rm block}\mid X_j)`$ and let L denote the $`\Pi`$ output density through $`n-N'`$. For fixed lower and upper truncations of $`\log l_j`$, its empirical average under $`\Pi`$ converges in probability to the corresponding average in the Gaussian block under its bridge with standard normal start. First use a continuous compact starting cutoff. Block variables minus their $`\Pi`$-conditional expectations given the block start average to zero by bounded martingale differences. Those conditional expectations can in turn be replaced in $`L^1(\Pi)`$, at cost $`O(1/\sqrt{N'})`$, by the base conditional expectations with block ratio: use the reasoning after (10), inserting any bounded sign measurable at the start. The latter expectations use the integral under product Q of $`l_j`$ times the clipped log, so the density convergence, uniform integrability on compact starts and empirical starting law give the claim. Then remove the cutoff.

For an upper bound the negative truncation can cost arbitrarily little in the limit by $`s(-\log s){\bf1}_{s<e^{-A}}\le A e^{-A}`$ for $`A\ge1`$. For positive tails the log of (13), enlarged to be nonnegative, has uniformly bounded second moment under the finite end weight $`H_{\rm end}/A_n`$. Indeed the normalized output sums have bounded moments of every fixed order under the base law conditionally at the start by (9) and concentration. For fixed S the conditional expectation of $`\varphi(z_{\rm end})^2`$ is $`O_S(e^{-c_S X_j^2})`$ by bounded centered score increments. Use conditional Cauchy–Schwarz and (5). Truncate the bound first at $`M_0`$; by (10) the probability under $`\Pi`$ that any block exceeds that level is $`O(1/M_0+M_0/\sqrt{N'})`$. Below that level the expected upper tails past A cost $`O(1/A+M_0/\sqrt{N'})`$ per block. Thus

```math
                 \sum_{j<M_0}\log l_j\le M_0\mathcal K+o_\Pi(J)
```

as an upper bound in probability.

Finally $`E_\Pi[L/\prod_j l_j]\le C`$. Indeed at any fixed early output, in each block the joint branch kernel of the hidden inputs, relative to Q on outputs and with the block ratio included, has total mass $`l_j`$ at every start. Divide successively by these strictly positive masses. What remains at the preamble is its conditional kernel of inputs at those outputs times $`H_{r_0}/A_n`$, of bounded mass since its output law is product Q and $`r_0\sim n`$. Integrate against L times the output reference to obtain the bound. Markov's inequality proves the second line of (8).

### 4. Competition and maximal error

Set $`k=\mathcal K/S`$, fix $`\epsilon'>0`$, and generate the ensemble with

```math
             \tau=\log(M/d)-(\tfrac12-k-3\epsilon')J .
```

Use $`2M`$ independent trees, listing the d largest likelihoods with any fixed order to break ties. We first show that on $`Z_n\ge\tau`$ the mean probability lost to competition is $`o(J/\sqrt n)`$.

At a fixed full output, define

```math
   A_l=E_{\rm tree}\big[e^{Z_n}{\bf1}_{\tau+l\le Z_n<\tau+l+1}\big]
             \quad (l=0,1,\ldots),\qquad
   D_0=E_{\rm tree} e^{Z_n}.
```

Here likelihood is zero on impossible paths. Under the full product reference $`Q^n`$, $`E A_l=O(1/\sqrt n)`$ uniformly. Indeed this is the true ensemble bin probability. Given the early path, the iid final part has bin probability bounded by

```math
     \frac{C}{\sqrt{N'}} \exp\left(-c\big(z_{N'}-l/\sqrt{VN'}\big)^2\right)
```

by the iid CDF bound after (11) and the normal density. Apply Lemma 2 to the shifted interval positions at $`n-N'`$. Also $`E_{Q^n}D_0^2\le n^{C_8}`$: under the true ensemble, each predictive output density is a mixture of the factors in (12), hence has squared integral at most $`1+C/r`$ with r slots remaining; the preamble and final iid part have density factor one. Iterate.

Conditional on the true path in bin j, Markov's inequality for the number of competitors at or above its likelihood gives a probability of loss at most

```math
      \min\left(1,\ 2n^{1/2-k-3\epsilon'}\sum_{l\ge j}e^{-l} A_l\right).
                                                                    \tag{14}
```

Under the true ensemble, $`D_0>n^{C_8+3}`$ has probability $`O(n^{-3})`$. Outside this event the terms $`l>L_0=\lceil(C_8+8)J\rceil`$ are negligible, also for $`j>L_0`$.

For each $`0\le j\le L_0`$ restrict first to $`|z_{N'}|\le B_1`$, with $`B_1>1`$ fixed. The excluded part of the true bin has probability $`O(e^{-cB_1^2}/\sqrt n)`$ by the conditional bin bound and Lemma 2. On these restricted early histories the true early measure is bounded by $`C_{B_1}\sqrt{N'/n}`$ times $`\Pi`$. Consequently the part of each such bin with $`L>n^{k+\epsilon'}`$ has true probability $`o(1/\sqrt n)`$, by (8) and the conditional bin bound. At smaller L, exclude the full-output event

```math
             E=\{\exists\,l\le L_0:\ A_l>n^{-1/2+k+2\epsilon'}\}.
```

Its reference probability is $`O((1+L_0)n^{-k-2\epsilon'})`$. Given the full early history the remaining outputs have law $`Q^{N'}`$ in the true ensemble. Hence the true probability of E on the restrictions, without even a bin restriction, is at most

```math
                C_{B_1}\sqrt{N'/n}\, n^{k+\epsilon'} Q^n(E)
                           =o(1/\sqrt n),
```

since $`N'`$ is only polylogarithmic. Else (14) costs $`O(n^{-\epsilon'} e^{-j}+n^{-3})`$. Multiply by the bin probabilities, sum and then let $`B_1`$ increase. This proves the mean competition bound.

We need the first line of (8) **per retained tree**, not only in the ensemble. A tree with its inputs fixed need not have a regular sequence of conditional variances. This is the purpose of the preamble. Reveal its whole tree first. For each reached output prefix y of length $`l_0`$, average over the remaining subtree and channel. The conditional continuation estimate after (8), with shifted s, applies uniformly to this prefix. Taylor expansion in its initial shift gives the first line of (8) plus

```math
        \frac{\varphi(s/\sqrt n)}{\sqrt n}
                         \sum_{i\le l_0} U(x_i,y_i)+o(J/\sqrt n).
```

Indeed $`l_0=O(J)`$ and the quadratic error is $`O(J^2/n)`$. The sum has mean zero under **every fixed preamble tree**. Thus this conditional average over all reached prefixes has the value in (8) up to $`o(J/\sqrt n)`$.

The actual terminal threshold probability for a single random tree, given its preamble tree, is an average of independent random variables in $`[0,1]`$ from the separate subtrees, with weights the probabilities of the corresponding prefixes. Its conditional variance is at most the sum of squared weights. The expectation of that sum equals

```math
             \left(\sum_xP_*(x)\sum_y W_x(y)^2\right)^{l_0},
```

by multiplicativity of expected collision weights. The parenthesis is strictly below one because $`V>0`$ and $`P_*`$ is positive. Choose $`A_0`$ so this is $`O(n^{-4})`$. Chebyshev's inequality proves that a proportion $`1-o(1)`$ in expectation have the individual estimate (8), at a little-oh tolerance tending to zero sufficiently slowly. By the mean competition bound and Markov's inequality, the same holds for individual loss $`o(J/\sqrt n)`$. Therefore some realization has at least M messages meeting both estimates. Restrict to them, preserving the tie order, which cannot hurt any remaining message.

For any fixed coefficient increment $`b_0`$, take

```math
    \log(M/d)=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
                                +(\tfrac12+b_0)J+o(1)
```

by rounding. This is possible uniformly since $`C>0`$. In the first line of (8) the argument of $`\Phi`$ equals
$`-\Phi^{-1}(\varepsilon)-(b_0+k+3\epsilon')J/\sqrt{nV}+o(1/\sqrt n)`$.
It follows that every retained message meets the required error for large n if
$`b_0<(\mathcal R-\mathcal K)/S-3\epsilon'`$.
Let the tolerance tend to zero. This proves (3). All limits at fixed channel parameters and fixed finite policies were uniform on compact normalized starts, or proved along every convergent sequence of such starts, which gives the stated uniformity.
