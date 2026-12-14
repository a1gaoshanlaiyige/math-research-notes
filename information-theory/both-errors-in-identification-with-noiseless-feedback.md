# Both errors in identification with noiseless feedback
## A converse for switching between entropy maximizers

*Research draft. A proposed answer to the compound-dispersion question for deterministic identification in Mross, Deppe and Jorswieck. The proof does not assume any coding theorem. No claim of priority or external verification.*

> **导读**　接收者只问“发送的是不是我关心的那个消息”，发送者并不知道他关心哪一个。无噪声反馈使双方能从前一段的输出中获得相同的随机串。若随机串目前提供的随机性不足，就用大方差符号追赶；足够时，改用小方差符号守住。这里给这种切换一个反向界，也让漏认和误认的两笔预算都进入二阶项。比较函数的修正不只随时间变，还随当前位置的平方变，这样可把码长损失压到对数级。这里估计的是消息数的二重对数，不是普通传输的单对数。

### 1. Statement

Fix a finite discrete memoryless channel W. Its row at x is $`W_x`$. Discard unused output symbols. Assume there are at least two distinct rows. This is equivalent to positive transmission capacity; all we need operationally is the elementary tag construction in §5.

There is noiseless output feedback, with $`Y^{i-1}`$ known when selecting input i. For each of N possible messages j, choose a deterministic encoding tree (an input at every output prefix of length below n) and a test set $`D_j\subseteq\mathcal Y^n`$. The randomized version allows the sender a private random choice of tree for each message. There is no shared random seed. Let $`P_j`$ be the law of the n outputs when j is sent, averaging any private randomness. Require

```math
     P_j(D_j^c)\le\lambda_1,\qquad
     P_j(D_k)\le\lambda_2\quad (j\ne k).
```

Let $`N^*(n,\lambda_1,\lambda_2)`$ be the largest N, in the indicated version. All logarithms here are natural.

Use the following sets of possible one-step output laws:

```math
   \mathcal A=\{W_x:x\in\mathcal X\}
       \quad\text{(deterministic)},\qquad
   \mathcal A=\operatorname{conv}\{W_x:x\in\mathcal X\}
       \quad\text{(randomized)} .
```

At every reached prefix, for a fixed message, the next conditional law belongs to this set. In the randomized model the mixture uses the posterior of the tree. Conversely, any assignment of such laws to prefixes can be realized: in the randomized case preselect the input at each node independently from a mixture realizing its law. The event of reaching the node does not inspect that node's choice.

Write

```math
 \begin{split}
  h&=\max_{Q\in\mathcal A}H(Q),\qquad
  \mathcal A_*=\{Q\in\mathcal A:H(Q)=h\},\\
  a^2&=\min_{Q\in\mathcal A_*}\operatorname{Var}_{Q}(-\log Q(Y)),\qquad
  b^2=\max_{Q\in\mathcal A_*}\operatorname{Var}_{Q}(-\log Q(Y)).
 \end{split}                                                        \tag{1}
```

Use nonnegative square roots. In the randomized model $`a=b`$, by strict concavity. Let $`\Phi`$ denote the standard normal distribution function. For $`b>0`$ define

```math
 R_{a,b}(\lambda)=
 \begin{cases}
  a\Phi^{-1}\!\left(\dfrac{\lambda(a+b)}{2a}\right),
                     &0<\lambda\le a/(a+b),\\
  b\Phi^{-1}\!\left(\dfrac{\lambda(a+b)+b-a}{2b}\right),
                     &a/(a+b)<\lambda<1.
 \end{cases}                                                        \tag{2}
```

For $`a=0<b`$ only the second line is used. Put $`R_{0,0}=0`$.

**Theorem 1.** For either version, and fixed positive $`\lambda_1,\lambda_2`$ with $`\lambda=\lambda_1+\lambda_2<1`$,

```math
      \log\log N^*(n,\lambda_1,\lambda_2)
             = nh+\sqrt n\,R_{a,b}(\lambda)+O_{W,\lambda_1,\lambda_2}(\log n).
                                                                    \tag{3}
```

For $`b=0<h`$ the remainder is $`O_{W,\lambda_1,\lambda_2}(1)`$.

More generally fix $`0<\eta<1/2`$ and let $`\lambda\in[\eta,1-\eta]`$. For $`m_0=\min(\lambda_1,\lambda_2)>0`$ with $`\log(1/m_0)=o(n)`$, the remainder in (3) is

```math
           O_{W,\eta}(\log n+\log(1/m_0)).                         \tag{4}
```

In particular, if one error tends to zero with log reciprocal $`o(\sqrt n)`$ while the other tends to a fixed interior value, the second-order term uses that value. Neither error is required to be less than one half separately.

**Comparison with the question.** The definitions are those of [Mross, Deppe and Jorswieck, *The Second-Order Coding Rate of Identification with Noiseless Feedback*, Definitions 1–4 and 7](https://arxiv.org/pdf/2611.41107#page=2) (MDJ), up to units. Their second-order single-error parameter first fixes both errors and then sends the second error to zero. Their Theorem 2 treats the simple-dispersion converse and [Theorems 4–5](https://arxiv.org/pdf/2611.41107#page=4) give the randomized single-error result. In [§IV, p. 5](https://arxiv.org/pdf/2611.41107#page=5) they give the switching expression (2) as a lower bound for the deterministic compound-dispersion example, with ratio $`a/b`$, and ask if one can do better. The limit of (3) in their order gives equality. The switching idea goes back to [Wagner, Shende and Altuğ, Theorem 2](https://arxiv.org/pdf/1908.11428#page=5) for **transmission**. The common-output and hashing construction is classical and is used in MDJ §V. Here the converse has to bound all causal output laws. For fixed errors the direct part must also spend some false-positive allowance on outputs which are too probable to hash efficiently.

### 2. Self-information on the output tree

Let P be the output law from any causal policy of one-step laws in $`\mathcal A`$, for a single message. With $`Q_i=P(Y_i\in\cdot\mid Y^{i-1})`$, set

```math
      Z_n=-\log P(Y^n)=nh+\sum_{i=1}^n U_i,\qquad
      U_i=-\log Q_i(Y_i)-h.
```

Only positive probabilities are evaluated. When $`b>0`$ put

```math
 F(z)=
 \begin{cases}
  \dfrac{2b}{a+b}\Phi(z/b), &z\le0,\\
  1-\dfrac{2a}{a+b}\Phi(-z/a), &z>0,
 \end{cases}                                                        \tag{5}
```

with second branch one for $`a=0`$. Thus $`F(-R_{a,b}(\lambda))=1-\lambda`$.

**Lemma 2.** For $`b>0`$, uniformly in real z,

```math
       \sup_P P\{Z_n\ge nh-z\sqrt n\}
                    =F(z)+O_W\!\left(\frac{\log n}{\sqrt n}\right). \tag{6}
```

The lower estimate uses only laws from $`\mathcal A_*`$, switching between the two variance endpoints.

Here are the one-step controls. For any $`Q\in\mathcal A`$ and $`U=-\log Q(Y)-h`$ under Q, write $`g=h-H(Q)`$ and $`V=\mathbb E U^2`$, a raw second moment. Then

```math
 \mathbb E U=-g,\qquad
 \operatorname{dist}(V,[a^2,b^2])\le C_W\sqrt g,\qquad
 \sup_{Q\in\mathcal A}\mathbb E e^{|U|/2}<\infty.                  \tag{7}
```

The last claim follows by summing square roots of probabilities. For a finite set of rows the middle claim follows from the positive gap off the maximizing set, or is immediate if every row maximizes. In the convex case the unique maximizing $`Q_*`$ has full support: a small mixture of weight t adding a missing symbol would gain order $`t\log(1/t)`$ there against at most order t on its old support. The directional derivative of entropy toward Q is nonpositive, so

```math
        g\ge D(Q\Vert Q_*)\ge\tfrac12\|Q-Q_*\|_1^2.
```

The first bound follows by expanding the relative entropy, the second is Pinsker's inequality. The function $`Q\mapsto V`$ is Lipschitz in a neighborhood of $`Q_*`$, and bounded globally. This proves (7). The estimates apply **conditionally** at any prefix; there is no conditioning on future empirical frequencies.

### 3. A curved comparison function

We prove the local estimate for (6) in unscaled coordinates; t is the amount of time left, with a short extra smoothing interval. Constants below can depend on W. For $`a>0`$ let $`\phi(t,y)=F(y/\sqrt t)`$. For $`a=0<b`$ use instead the smooth continuation $`\phi(t,y)=2\Phi(y/(b\sqrt t))`$ of the negative half. With $`v=b^2`$ on the negative half and $`v=a^2`$ on the positive half (always $`v=b^2`$ for the continuation), we have

```math
     \phi_y=\frac{2}{(a+b)\sqrt{2\pi t}}e^{-y^2/(2vt)},\qquad
     \phi_{yy}=-\frac{y}{vt}\phi_y,\qquad
     \phi_t=\frac v2\phi_{yy}=-\frac y{2t}\phi_y .                  \tag{8}
```

Either adjacent v works at zero. For $`a>0`$ these derivatives are continuous across zero. In that case v maximizes $`v'\phi_{yy}`$ over $`a^2\le v'\le b^2`$. The same assertion holds for the continuation when $`y\le0`$.

Let $`J=\log n`$, $`T=\lceil L J\rceil`$. Use two signs $`\sigma=+1,-1`$. In the central region put

```math
     H(t,x)=K(A\log t+x^2/t),\qquad
     y=x+\sigma H(t,x),\qquad
     G_\sigma(t,x)=\min(1,\phi(t,y)).
                                                                    \tag{9}
```

For $`a>0`$ the cap is immaterial. Outside $`|x|\le D\sqrt{tJ}`$ use 0 on the negative side and 1 on the positive side. Constants are chosen as follows. Fix B so large that, uniformly in (7),
$`\mathbb E[(1+|U|^6)1_{\{|U|>BJ\}}]\ll_W n^{-12}`$.
Take D large enough for Gaussian errors below, then A larger than $`10+\sup V`$, then K sufficiently large, and lastly L sufficiently large. They are fixed, independent of n. For $`T\le t\le T+n`$, even in $`|x|\le 2D\sqrt{tJ}`$, arrange

```math
   \frac{K|x|}{t-1}\le .01,\qquad
   KA\log t\le .01\sqrt t,\qquad
   |y-x|\le .01(|x|+\sqrt t).                                      \tag{10}
```

The first bound follows by increasing L, the second for sufficiently large n after the constants are fixed. The truncation removes any need for a quadratic shift at extremely large distances.

**Local comparison.** For $`T<t\le T+n`$ at integer times:

```math
 \begin{split}
       \mathbb E G_+(t-1,x+U)&\le G_+(t,x)+O_W(n^{-8})
                           &&\text{for every allowed law},\\
       \mathbb E G_-(t-1,x+U)&\ge G_-(t,x)-O_W(n^{-8})
                           &&\text{for the selected maximizing law}.
 \end{split}                                                        \tag{11}
```

In the second line select a law of entropy h and variance v in (8), using the shifted y of (9) in the central region. Outside, either endpoint suffices. If $`a=0`$, require the second line only for $`x\le-D'\log n`$ for a fixed $`D'>B`$; we will stop using it before crossing the threshold.

To verify (11), first note that for $`|x|\ge D\sqrt{tJ}/2`$, both the current and next values differ from the same 0 or 1 by $`O_W(n^{-10})`$ on $`|U|\le BJ`$. Indeed the sign is unchanged and $`|x+U|\ge D\sqrt{tJ}/3`$ for L large. Apply (10) where needed and the Gaussian tails with D large. Thus we can assume $`|x|< D\sqrt{tJ}/2`$, so both points are central on $`|U|\le BJ`$. For the upper estimate when $`a=0`$, if $`y\ge0`$ the bound is automatic; otherwise use the continuation as an upper bound at the next point. For the lower estimate when $`a=0`$, the stated restriction on x keeps both shifted points negative on the truncated event.

Write $`w=1+x^2/t`$, $`c_t=-(t-1)\log(1-1/t)`$ and $`l=1+2\sigma Kx/(t-1)`$. The displacement of the argument in (9) is exactly

```math
  d=x+U+\sigma H(t-1,x+U)-y
     =lU+\frac{\sigma K}{t-1}\left(U^2+\frac{x^2}{t}-A c_t\right).
                                                                    \tag{12}
```

In particular $`c_t=1+O(1/t)`$ and

```math
 \mathbb E d=-l g+\frac{\sigma K}{t-1}(V+x^2/t-A c_t),\qquad
 \mathbb E d^2=l^2V+O_W(Kw/t).
```

Here and below the constants in the local Taylor bounds can be taken independent of K for all sufficiently large L depending on K. Indeed $`Kw/t`$ can be made arbitrarily small, A is fixed, and (7) controls the first four moments.

We claim the expansion

```math
 \mathbb E\phi(t-1,y+d)-\phi(t,y)
     =\phi_y(t,y)\left(\mathbb E d
                   -\frac{y}{2vt}(l^2V-v)
                   + O_W(w/t)\right)+O_W(n^{-10}).                \tag{13}
```

For details, on $`|U|\le BJ`$ one has $`|d|\le 2|U|+1`$ for L large. At $`t-1\le t'\le t`$, and $`y'`$ between y and $`y+d`$,

```math
 \begin{split}
 \phi_y(t',y')&\le C_W e^{|U|/4}\phi_y(t,y),\\
 |\phi_{yyy}|+|\phi_{ty}|+|\phi_{tt}|
       &\le C_W\phi_y(t',y')\frac{1+(y')^2/t'}{t'} .
 \end{split}
```

For the first inequality use (8): changing time downward does not enlarge the exponential at y, and moving in space costs at most $`\exp(C_W |y|\,|d|/t)`$ even across zero, since in the latter case $`|d|\ge|y|`$. Choose L to make $`|y|/t`$ sufficiently small. The second line follows by differentiating (8) on the two sides, using $`|y'|/t'\le1`$. For the third spatial derivative the one-sided bounds suffice since the second derivative is continuous. Taylor expansion first in time at $`y+d`$, then in space, now costs $`O_W(\phi_y(t,y)w/t)`$ in expectation by (7), including the mixed term. The discarded tail costs $`O_W(n^{-10})`$, by boundedness of $`\phi`$ and the moment cutoff. Replacing $`\mathbb E d^2`$ by $`l^2V`$ has the asserted cost since $`K|y|/t`$ is bounded. This verifies (13).

Multiply the bracket in (13) by $`\sigma`$. For the lower comparison we have $`g=0,\ V=v`$. For the upper one, by (7) and the maximizing choice of v,

```math
        -l g-\frac{y}{2vt}l^2(V-v)
                \le -l g+C_W\sqrt g\,|y|/t
                \le C_W y^2/t^2\ll_W w/t .
```

In either case the remaining principal terms after this multiplication are

```math
 \frac K{t-1}
 \left(V+\frac{x^2}t-A c_t
             -\frac{2xy}t\left(1+\frac{\sigma Kx}{t-1}\right)\right)
             \le -\frac{K w}{2t}.                                 \tag{14}
```

Indeed (10) gives $`2xy(1+\sigma Kx/(t-1))\ge 1.9x^2-.1t`$, and $`A>\sup V+10`$. Choose K large enough to dominate the $`O_W(w/t)`$ in (13) and the drift estimate. As $`\phi_y>0`$, this proves (11). The negative quadratic term in (14) is what permits a shift of order only $`\log n`$ at a central quantile: it controls the growth of relative Taylor errors with distance from the origin.

### 4. Terminal comparison

Put $`X_i=z\sqrt n+\sum_{j\le i}U_j`$. Use $`t=T+n-i`$ after i steps and evaluate $`G_\sigma(t,X_i+\sigma D'J)`$. Increase $`D'>B`$ after L is fixed so that $`D'J>D\sqrt{TJ}`$. At time n the upper function is 1 on $`X_n\ge0`$, while the lower one is zero on $`X_n<0`$. Iterating (11) proves the two bounds in (6), up to checking the initial values, if $`a>0`$. The upper estimate works unchanged for $`a=0`$.

For the lower estimate with $`a=0`$, if $`X_0\ge0`$ use a zero-variance maximizing law throughout: then every $`U_i=0`$. Otherwise use the lower comparison until $`X_i\ge0`$ for the first time, and use this same zero-variance law thereafter. Before that time $`X_i-D'J<-D'J`$, justifying every application of (11). At the first crossing the value of the stopped function is at most one, and the terminal success is certain. Without a crossing the lower function ends at zero. Thus its stopped expectation is bounded by the success probability, and summing (11) through the stopping time costs $`O_W(n^{-7})`$.

Finally, for either sign,

```math
       G_\sigma(T+n,z\sqrt n+\sigma D'J)=F(z)+O_W(J/\sqrt n)
```

uniformly in z. Inside the central region the two shifts have magnitude $`O_W(J)`$, F is Lipschitz, and rescaling by $`\sqrt{n/(T+n)}`$ costs $`O_W(T/n)`$ since $`|uF'(u)|`$ is bounded where defined. Outside the central region both terms are within $`O_W(n^{-8})`$ of the corresponding endpoint. This proves Lemma 2.

### 5. Two counting bounds, with both error budgets

The following details explain the use of the sum of errors, not just a single-error limit.

**Heavy records.** Suppose that for some $`s\ge0`$ and $`0<\delta<1`$, for every law P on the length n output tree generated by an admissible policy,

```math
         P\{P(Y^n)>e^{-s}\}>\lambda+\delta .                        \tag{15}
```

For each message list its heavy leaves, those of probability greater than $`e^{-s}`$, in a fixed order. Record their identities and their probabilities rounded down to multiples of $`\delta e^{-s}`$. There are at most $`e^s`$ entries, so less than or equal to $`\delta`$ total mass is lost. Distinct messages cannot have the same record: it would supply a common submeasure of mass greater than $`\lambda`$, whereas the overlap of $`P_j,P_k`$ is at most $`P_j(D_j^c)+P_k(D_j)\le\lambda`$. Counting records, using at most $`|\mathcal Y|^n`$ identities and $`1+\lfloor e^s/\delta\rfloor`$ possible mass indices per entry, gives

```math
       \log\log N^*\le s+\log(n+s+\log(1/\delta)+1)+O_W(1).        \tag{16}
```

Here and below double logarithms are used when there are at least two messages; an upper bound is vacuous for fewer.

**Light leaves.** Conversely, let a length m common-prefix law P, generated by an allowed policy independent of the message, satisfy

```math
 \begin{split}
     H_{\rm heavy}&=P\{P(Y^m)>e^{-s}\}\le\lambda-8\delta,\\
     &\max_y P(y)\le\delta,\qquad 0<\delta\le m_0/16 .
 \end{split}                                                        \tag{17}
```

The prefix outcome is known to sender and receiver. On a subset of the heavy leaves of mass at most
$`\min(H_{\rm heavy},\lambda_2-3\delta)`$
and within $`\delta`$ of that number, accept **every** query. On the other heavy leaves reject every query. The subset exists by the atom bound and adding leaves in order until the next one would exceed the target. Thus the heavy contribution to the first error is at most
$`(H_{\rm heavy}-\lambda_2+3\delta)_++\delta\le\lambda_1-2\delta`$;
that to the second error is at most $`\lambda_2-3\delta`$.

On each light leaf y assign message j a color $`c(j,y)`$ from $`r=\lceil2/\delta\rceil`$ choices. The sender transmits that color with maximal error at most $`\delta`$ in a further $`O_W(1+\log(1/\delta))`$ uses; the receiver accepts k just when the decoded color matches $`c(k,y)`$. A tag code of this length follows by taking r independent random binary strings of length l, using two inputs with distinct rows. The probability that some pair differs in fewer than $`l/4`$ positions is at most $`r^2 e^{-c l}`$ by the binomial tail. For a fixed good set, maximum likelihood makes maximal error at most $`r \beta^{l/4}`$, with $`\beta<1`$ the sum of square roots of the pairwise products of the two rows. Indeed the probability that a given competitor beats or ties the true string is bounded by their output affinity, by summing square roots over that event. Taking l large enough gives both conclusions.

Choose all colors independently and uniformly in the design. For each distinct pair the light mass of color collisions is a sum of independent variables in intervals of lengths $`P(y)`$, of total mean at most $`\delta/2`$, with sum of squared lengths at most $`e^{-s}`$. Hoeffding's bound shows that the probability the mass exceeds $`\delta`$ is at most $`\exp(-\delta^2 e^s/2)`$. A union bound gives fixed colors for $`N=\lfloor\exp(\delta^2 e^s/8)\rfloor`$ messages, once $`\delta^2 e^s`$ is large. The light contribution to the first error is at most $`\delta`$; to the second, at most $`2\delta`$. Therefore, allowing padding to length n if needed,

```math
       \log\log N^*(n,\lambda_1,\lambda_2)
               \ge s-2\log(1/\delta)-O(1)
 \quad\text{if}\quad n-m\ge C_W(1+\log(1/\delta)).                 \tag{18}
```

No randomness in the design is needed during use. In particular, if the prefix policy uses only rows, the entire code is deterministic.

### 6. Quantiles and the zero-variance cases

First suppose $`b>0`$, hence $`h>0`$. For $`\lambda\in[\eta,1-\eta]`$ the derivative of F is bounded below by a positive constant near the quantiles $`-R_{a,b}(\lambda)`$. This is also true when $`a=0`$, since then these quantiles stay strictly negative. For a sufficiently large constant C depending on W and $`\eta`$, use

```math
        s=nh+\sqrt n\,R_{a,b}(\lambda)+C\log n .
```

Lemma 2 gives (15) with $`\delta=1/n`$, by taking complements with the strict heavy threshold. Thus (16) proves the upper bound.

For the lower bound take $`\delta=\min(1/n,m_0/16)`$ and reserve $`\lceil C_W(1+\log(1/\delta))\rceil`$ final uses, leaving $`m=n-o(n)`$. Put

```math
        s=mh+\sqrt m\,R_{a,b}(\lambda)-C\log m .
```

The lower policy of Lemma 2 gives heavy mass at most $`\lambda-8/m`$ with C large enough. Every entropy maximizer has largest atom at most a common $`\rho<1`$, by compactness and $`h>0`$; the prefix atoms are at most $`\rho^m\le\delta`$ eventually. Thus (17)–(18) apply. Replacing m by n in the main terms costs $`O_{W,\eta}(n-m)`$, giving (3)–(4).

Suppose now $`b=0<h`$. For the lower bound use any maximizing law at every prefix node. Then $`Z_m=mh`$ almost surely, so $`s=mh`$ leaves no heavy mass. Take $`\delta=m_0/16`$ and the corresponding tag length in (18); this proves the stated lower bounds.

In the randomized case the maximizing law is uniform on the whole output alphabet by full support and zero variance. Hence $`h=\log|\mathcal Y|`$ and there are at most $`2^{|\mathcal Y|^n}`$ distinct tests. Tests must be distinct by the two error inequalities, giving the upper bound with bounded remainder.

In the deterministic case choose a fixed $`\theta>0`$ so small that

```math
      \mathbb E_Q\exp\{\theta(-\log Q(Y)-h)\}\le1
                      \quad\text{for every row Q}.
```

Indeed for maximizing rows the increment vanishes and for each other row the derivative at zero is negative. There are only finitely many rows. Consequently $`\exp(\theta(Z_i-ih))`$ is a nonnegative supermartingale starting at one. Choose a fixed c with $`1-e^{-\theta c}>1-\eta`$; by stopping at the first excess, the leaves satisfying $`Z_i\le ih+c`$ for every prefix have total mass greater than $`\lambda`$. For each message record just the input choices at positive-probability prefixes still satisfying all these inequalities. At depth i there are at most $`e^{ih+c}`$ such prefixes. Listed in a fixed traversal order, these choices recover the entire retained tree: from the current prefix probability and its input compute all child probabilities and decide which children to keep. Two identical records give identical retained leaf masses, impossible by the overlap bound. Since $`h>0`$, the total length of each record is $`O_{W,\eta}(e^{nh})`$ over the fixed input alphabet. This proves $`\log\log N^*\le nh+O_{W,\eta}(1)`$.

Finally if $`h=0`$, only the deterministic model is possible under the distinct-row assumption. Every row is a point mass. Writing r for the number of distinct output symbols possible, we have exactly $`N^*=r^n`$: outputs must be distinct and all strings can be realized. This agrees with (3) and (4). If the distinct-row assumption itself is dropped and all rows coincide, all messages have the same output law and $`N^*=1`$; this is why we excluded that case.

### 7. A boundary example

Use two rows

```math
         (1/2,1/2,0),\qquad
         (r,(1-r)/2,(1-r)/2).
```

Choose $`1/3<r<1`$ such that the second row has entropy $`\log 2`$; existence and uniqueness follow by strict decrease on this interval from $`\log 3`$ to zero. For deterministic identification $`a=0<b`$: the first row produces a constant amount of self-information, and the second has positive variance. At every fixed $`0<\lambda<1`$, the coefficient (2) is
$`b\Phi^{-1}((1+\lambda)/2)>0`$, even for arbitrarily small fixed positive error sum. This is a case where the flat side of (5) matters. One can keep trying with the variable row, and after the threshold is reached the other row preserves the gain. This example concerns fixed-length identification, not a stopping-time transmission code.
