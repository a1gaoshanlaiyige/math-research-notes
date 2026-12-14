# The two variances for channel coding with feedback
## A block test and a predictable repair for finite discrete memoryless channels

*Research draft. A candidate converse to compare with Wagner, Shende and Altuğ. The proof below is self-contained up to elementary finite-dimensional convexity and probability. Not externally reviewed; no claim of priority.*

> **导读**　在已知的二阶可达公式里，两个方差来自所有达到容量的输入分布。旧的普遍上界却要在单个输入符号上取极值，两者一般不同。这里先不去猜发送者下一次会选哪个符号，而是检验它在若干连续时间块中实际用了哪些符号、各多少次。离最优分布太远的块对传输成功率贡献很小。仍然不能对“没有坏块”作条件化，那会破坏鞅结构。我们改写那些已不可能满足块末方差预算的路径，保留每一条好路径。由此得到与可达公式相同的两端，并给出有限码长误差。这里是固定码长、无代价约束、无噪声的因果输出反馈，接收者要译出消息，不是只回答“是不是某个指定消息”。

### 1. The result

Let W be a **fixed** channel with finite input and output alphabets $`\mathcal X,\mathcal Y`$. At time i the sender chooses a symbol $`X_i`$ from the message J and all outputs through $`i-1`$. Then $`Y_i`$ is sampled from $`W_{X_i}=W(\cdot\mid X_i)`$, independently of the preceding variables given that symbol. J is uniform on M messages. At time n the receiver lists at most d messages from the output string. Allow $`1\le d\le M`$, and write $`P_s(n,M,d)`$ for the best average probability of including J. It suffices to optimize over deterministic rules, by revealing and then fixing all random seeds. With d equal to 1 this is ordinary fixed-length transmission.

Use natural logs. Write $`C=\max_P I(P,W)`$, $`\mathcal P_*=\{P:I(P,W)=C\}`$, and $`Q_*=PW`$ for any maximizer. Remove unused outputs. The common output law $`Q_*`$ has full support, as recalled in §2. Define

```math
      v_x=\operatorname{Var}_{Y\sim W_x}
                \log\frac{W_x(Y)}{Q_*(Y)},\qquad
      a^2=\min_{P\in\mathcal P_*}\sum_x P(x)v_x,\qquad
      b^2=\max_{P\in\mathcal P_*}\sum_x P(x)v_x.                    \tag{1}
```

Take $`0\le a\le b`$. For $`b>0`$ put

```math
 F_{a,b}(z)=
 \begin{cases}
   \dfrac{2b}{a+b}\Phi(z/b),&z\le0,\\
   1-\dfrac{2a}{a+b}\Phi(-z/a),&z>0 ,
 \end{cases}                                                       \tag{2}
```

using the standard normal CDF and the value one on the second branch when $`a=0`$. The function is continuous, including at zero.

**Theorem 1.** If $`b>0`$, uniformly in M and d,

```math
  P_s(n,M,d)= F_{a,b}\left(\frac{nC-\log(M/d)}{\sqrt n}\right)
                    +O_W\left(n^{-\gamma}\log^2(2n)\right),\qquad
     \gamma=\begin{cases}1/12,&a>0,\\1/48,&a=0.\end{cases}           \tag{3}
```

In particular let $`M^*_{\rm fb}(n,\varepsilon)`$ be the largest M for d equal to one and error at most a fixed $`\varepsilon\in(0,1)`$. For either average or maximal error,

```math
 \log M^*_{\rm fb}(n,\varepsilon)
     = n C+\sqrt n\,R_{a,b}(\varepsilon)
                    +O_{W,\varepsilon}\left(n^{1/2-\gamma}\log^2(2n)\right),
                                                                    \tag{4}
```

where $`R_{a,b}(\varepsilon)=-F_{a,b}^{-1}(1-\varepsilon)`$. Equivalently, for $`b>0`$,

```math
 R_{a,b}(\varepsilon)=
   \begin{cases}
    a\Phi^{-1}(\varepsilon(a+b)/(2a)),&0<\varepsilon\le a/(a+b),\\
    b\Phi^{-1}((\varepsilon(a+b)+b-a)/(2b)),&a/(a+b)<\varepsilon<1 .
   \end{cases}                                                      \tag{5}
```

For $`a=0`$ only the second line is used. When $`b=0`$, (4) holds with $`R_{0,0}=0,\ \gamma=1/48`$; we do not assert (3) at a step discontinuity.

**Comparison.** In [Wagner, Shende and Altuğ, *A New Method for Employing Feedback to Improve Coding Performance*](https://arxiv.org/pdf/1908.11428#page=5), abbreviated WSA, Theorem 2, equation (13), gives (5) as an achievable second-order term for $`a>0`$. Their Theorem 3 gives the converse for $`0<a=b`$. Their [Theorem 4 and the paragraph after (14)](https://arxiv.org/pdf/1908.11428#page=6) use the extrema of the individual $`v_x`$ in the upper bound, with a positivity assumption. This need not yield (1). We seek a matching converse with (1) in general. The switching principle and the form of the profile in (2) are not claimed as new. We give the achievability argument too, to match the finite-block error and cover zero lower variance. No result about variable stopping times, input costs or growing alphabets is used or inferred.

### 2. The variance interval of a near maximizer

Strict concavity of entropy on output distributions and linearity of the subtracted conditional entropy give the common $`Q_*`$. If an output absent from $`Q_*`$ were possible, mixing in a small mass t of a symbol producing it would gain $`\gg_W t\log(1/t)`$ in output entropy, against $`O_W(t)`$ on the old support and in conditional entropy. The one-sided derivative toward any point input at a maximizer now gives

```math
       d_x=C-D(W_x\Vert Q_*)\ge0,\qquad
       C-I(P,W)=\sum_xP(x)d_x+D(PW\Vert Q_*).                      \tag{6}
```

Here D is relative entropy, and the identity follows by adding and subtracting the log density of $`PW`$. Thus $`\mathcal P_*`$ is the slice $`PW=Q_*,\ P d=0`$ of the simplex. In particular $`d_x=0`$ on the support of every maximizing law.

There is a constant $`K_W`$ such that

```math
           {\rm dist}(Pv,[a^2,b^2])
                     \le K_W\sqrt{C-I(P,W)} .                      \tag{7}
```

Indeed maximizing $`Pv`$ on the indicated slice is a finite linear program. Its dual supplies finite multipliers $`\lambda`$ and c such that
$`Pv\le b^2+\lambda\cdot(PW-Q_*)+cPd`$
on the whole simplex: dualize the displayed equalities, including a constant for total mass one. Apply the same argument to $`-v`$ and use (6) and Pinsker's inequality. Equivalently one may take supporting affine majorants of the piecewise-linear upper and lower value functions of this finite program. The coefficient $`K_W`$ need not be uniform over channels.

For a block of length m let $`P`$ denote the empirical distribution of its actual input symbols. The block sum of conditional variances of the log ratios to $`Q_*`$, given the message and the running output history just before each use, is exactly $`mPv`$. This is a realized sum of predictable quantities, **not** the conditional variance after learning P.

### 3. Excluding bad blocks only on successful paths

Partition the n positions into B deterministic consecutive blocks of lengths $`m_j\in\{\lfloor n/B\rfloor,\lceil n/B\rceil\}`$, with $`1\le B\le n/2`$. Fix an arbitrary code and write

```math
      \Lambda(J,y^n)=\prod_{i=1}^n W(y_i\mid X_i(J,y^{i-1})),\qquad
      R=\log(M/d),\qquad \mathcal S=\{J\text{ is listed}\}.
```

For any **fixed** probability law Q on output strings with full support, and any $`t>0`$,

```math
    \Pr\{\mathcal S,\ \log(\Lambda(J,Y^n)/Q(Y^n))<R-t\}\le e^{-t}.   \tag{8}
```

Indeed sum the bound $`e^{R-t}Q(y^n)/M`$ over the listed indices and outputs.

Take the following deterministic family of reference laws:

* the product with all coordinates of law $`Q_*`$;
* for each block j and each type P of denominator $`m_j`$, replace the coordinates of that block alone by $`Q_P=(PW+Q_*)/2`$, keeping the independent product.

There are at most $`1+B(n+1)^{|\mathcal X|}`$ choices. They are fixed before transmission. If Q in this family has marginals $`Q_i`$, then

```math
  \log(\Lambda(J,Y^n)/Q(Y^n))-\sum_{i=1}^n D(W_{X_i}\Vert Q_i)
```

is a sum of bounded martingale differences for the filtration generated by J and the outputs so far. The bound depends only on W because $`Q_i\ge Q_*/2`$ and only nonzero transition probabilities can occur. Simultaneously for all these reference laws the absolute value is at most $`K\sqrt{n\log n}`$ except with probability $`O_W(n^{-3})`$ for K large enough depending only on W. This is the bounded-differences estimate and a union bound (the estimate follows also by exponentiating each centered difference with conditional moment bound $`e^{O_W(t^2)}`$). Apply (8) simultaneously as well, with $`t=(|\mathcal X|+7)\log n`$.

Only **after both tests** select, for block j, the reference with its realized input type $`P_j`$. Its divergence sum on that block is

```math
    m_j\{I(P_j,W)+D(P_jW\Vert Q_{P_j})\}
       \le m_j\{ C-\tfrac12(C-I(P_j,W))\}.                         \tag{9}
```

This uses convexity of relative entropy in the second argument and (6). Outside the block the sum is at most $`(n-m_j)C`$. Hence, apart from a set of probability $`O_W(n^{-3})`$, on **success** we have for every j

```math
     \tfrac12 m_j(C-I(P_j,W))
            \le nC-R+t+K\sqrt{n\log n}.                           \tag{10}
```

There is no assertion that a deliberately failing code uses good types. Nor did we condition the channel on a type.

For the upper bound we may assume $`R\ge nC-K'\sqrt{n\log n}`$, with $`K'=K'(W)`$ large. For $`b>0`$ smaller R already gives the upper bound in (3) by $`P_s\le1`$ and (2). We then obtain by (7), (10), up to the stated loss on success,

```math
         a^2-\xi\le P_jv\le b^2+\xi,\qquad
      \xi=K'' B^{1/2}(\log n/n)^{1/4}.                            \tag{11}
```

The constants may be enlarged. At the same time the first reference, $`Q_*^{\otimes n}`$, gives on these successful paths

```math
     \sum_{i=1}^n Z_i\ \ge R-nC-t,\qquad
     Z_i=\log\frac{W_{X_i}(Y_i)}{Q_*(Y_i)}
                          -C+d_{X_i}.                            \tag{12}
```

These $`Z_i`$ are bounded martingale differences with predictable variances $`v_{X_i}`$. Nonnegativity of $`d_x`$ is used in the inequality.

### 4. Repair without conditioning

Here is a general observation. Let bounded martingale differences $`Z_i`$, $`|Z_i|\le K_0`$, have predictable variances $`v_i`$. For each block of length m specify the allowable interval $`[mA,mD]`$ for their sum of variances, $`0\le A\le D\le K_0^2`$. There are bounded martingale differences $`\widehat Z_i`$ on an enlargement of the original space, still bounded by $`K_0`$, with the following properties:

1. the sum of their predictable variances lies in the interval in **every** block, almost surely;
2. on every original trajectory satisfying all interval tests, the differences are unchanged up to null sets, for every realization of the extra coins.

To see this, retain the original process even after any changes, and reveal one extra independent fair sign at each step. Within a block let s be the accumulated **repaired** variance before a step, with l steps still to come after this one. Project $`v_i`$ onto

```math
           [0,K_0^2]\ \cap\
          [mA-s-lK_0^2,\ mD-s].                                  \tag{13}
```

This interval is nonempty: initially a completion is possible, and any value in (13) keeps that property. The result $`v'_i`$ is predictable. If $`v_i`$ lies in (13), retain $`Z_i`$; otherwise use the new sign times $`\sqrt{v'_i}`$. The old increment in the enlarged filtration still has its original conditional law before this step. Thus the conditional mean is zero and the variance is $`v'_i`$. At the end of the block the remaining budget condition gives the desired interval. On a good trajectory, until any first change one has used exactly the original variances and the actual future variances supply a possible completion. A first change is therefore impossible.

Use this with $`A=\max(0,a^2-\xi),\ D=\min(K_0^2,b^2+\xi)`$, increasing $`K_0`$ as needed. We conclude from (11)–(12) that

```math
         P_s\le \Pr\left\{\sum_{i=1}^n\widehat Z_i\ge R-nC-t\right\}
                             +O_W(n^{-3}).                         \tag{14}
```

The repaired process does not have to be a channel encoder. The bound uses its **unconditional** tail, which contains the successful good trajectories.

### 5. A two-sided heat calculation

Suppose $`b>0`$, and let $`0<A_0\le b`$. For $`t>0`$ put

```math
             f(t,x)=F_{A_0,b}(x/\sqrt t).
```

It has a continuous second derivative in x, including at zero. Indeed

```math
   f_x(t,x)=\frac{2}{(A_0+b)\sqrt{2\pi t}}\exp(-x^2/(2v t)),
           \quad
      v=\begin{cases}b^2,&x<0,\\ A_0^2,&x\ge0.\end{cases}
```

It follows directly that

```math
       f_t(t,x)=\tfrac12\sup_{v\in[A_0^2,b^2]}v f_{xx}(t,x).       \tag{15}
```

The maximum uses the larger variance for negative x and the smaller one for positive x. At zero both sides vanish. For constants depending on b we have

```math
 \begin{split}
   |f_x|&\ll_b t^{-1/2},&
   |f_{xx}|&\ll_b A_0^{-1}t^{-1},&
   {\rm Lip}_x(f_{xx})&\ll_b A_0^{-2}t^{-3/2},\\
   |f_t|&\ll_b t^{-1},&
   |f_{tt}|&\ll_b t^{-2},&
   |f_{tx}|&\ll_b t^{-3/2}.
 \end{split}                                                       \tag{16}
```

These follow by bounding a fixed polynomial times a Gaussian separately on the two half-lines. Continuity at zero suffices for the Lipschitz estimate; no third derivative there is assumed.

For any martingale differences bounded by $`K_0`$, put $`h_j=m_j/n`$, let $`\Delta_j`$ be their j-th block sum divided by $`\sqrt n`$, and condition on the history before that block. Write this conditional expectation as $`\mathbb E_{j-1}`$. We have

```math
  \mathbb E_{j-1}\Delta_j=0,\qquad
  \mathbb E_{j-1}\Delta_j^2=h_j V_j,\qquad
  \mathbb E_{j-1}|\Delta_j|^3\ll_{K_0} h_j^{3/2},
```

where $`V_j`$ is the conditional expectation of the block average of the predictable variances. These are martingale orthogonality and the integrated bounded-differences tail. In particular (13) places $`V_j`$ in the same interval as the repaired block average.

Let $`\tau>0,\ \max_j h_j\le\tau\le1`$. Define $`t_j=1+\tau-\sum_{k\le j}h_k,\ x_j=x_0+\sum_{k\le j}\Delta_k`$ for a deterministic $`x_0`$. Set $`h=h_j,\ t=t_{j-1},\ x=x_{j-1}`$. Taylor expansion conditionally gives

```math
 \mathbb E_{j-1} f(t-h,x+\Delta_j)-f(t,x)
   =h\{-f_t(t,x)+V_j f_{xx}(t,x)/2\}
           + O_{b,K_0}\!\left(A_0^{-2}(h/t)^{3/2}\right).         \tag{17}
```

For example expand first in time at $`x+\Delta_j`$, use the $`f_{tx}`$ bound to move the derivative back to x, and expand the spatial part with the Lipschitz bound in (16). We have $`t-h\ge t/2`$. Since $`\max h_j\le2/B`$,

```math
   \sum_j h_j/t_{j-1}\le\log((1+\tau)/\tau),\qquad
   \sum_j(h_j/t_{j-1})^{3/2}\ll (B\tau)^{-1/2}
```

by integration. Thus for the repaired process (15)–(17) give

```math
 \mathbb E f(\tau,x_B)\le f(1+\tau,x_0)
       +O_{b,K_0}\left(
       \frac{\xi+|A_0^2-a^2|}{A_0}\log(2/\tau)
             +\frac{1}{A_0^2\sqrt{B\tau}}\right).                  \tag{18}
```

For a process taking $`V_j=b^2`$ if $`x_{j-1}<0`$, and $`V_j=a^2`$ otherwise, the estimate holds in both directions with $`\xi=0`$. This last observation does not require a repair.

For the upper bound in (14) put

```math
        s=(nC-R)/\sqrt n,\qquad
        \Delta=K_b\sqrt{\tau\log n},\qquad
        x_0=s+t_{\rm test}/\sqrt n+\Delta ,
```

where $`t_{\rm test}=(|\mathcal X|+7)\log n`$ is the t of (12). For sufficiently large $`K_b`$ the right tail of (2) ensures $`f(\tau,x_B)\ge 1-O(n^{-3})`$ on the threshold event in (14). Conversely, choosing $`x_0=s-t_{\rm test}/\sqrt n-\Delta`$ makes $`f(\tau,x_B)=O(n^{-3})`$ whenever the normalized sum is less than $`-s+t_{\rm test}/\sqrt n`$. In either case

```math
       f(1+\tau,x_0)= F_{a,b}(s)
          +O_{b,W}\left(\tau+\Delta+(\log n)/\sqrt n+|A_0-a|\right) \tag{19}
```

for $`A_0=a>0`$ or $`a=0`$. For the latter use
$`\sup_z|F_{A_0,b}(z)-F_{0,b}(z)|\le 2A_0/b`$, immediate from (2).

Here are explicit choices for large n, with B rounded down:

```math
 \begin{array}{c|ccc}
                 &B&\tau&A_0\\ \hline
    a>0           & n^{1/3}&n^{-1/6}&a\\
    a=0<b         & n^{1/4}&n^{-1/12}&n^{-1/32}
 \end{array}
```

In the first line $`\xi\ll_W n^{-1/12}\log^{1/4}n`$, and the two terms in (18) cost $`O_W(n^{-1/12}\log^{5/4}n)`$ altogether. In the second line $`\xi\ll_W n^{-1/8}\log^{1/4}n`$ and $`A_0^{-2}/\sqrt{B\tau}=n^{-1/48}`$. Thus (14), (18) and (19) prove the upper bound in (3). The estimates for the second line do not require the lower variance to be positive.

### 6. Reaching the profile

Take two maximizing input laws in (1), one for each endpoint. For each possible message independently generate a random encoding tree, that is, one input symbol at every output prefix, generated in order of increasing length. Use the same blocks as in §5 and take $`x_0=s-t_{\rm test}/\sqrt n-\Delta`$. At the start of a block along a branch, compute

```math
         x=x_0+\frac1{\sqrt n}
              \sum_{\text{past }i}
                 \left(\log\frac{W_{X_i}(Y_i)}{Q_*(Y_i)}-C\right)
```

from the message's symbols and the outputs on that branch. Use the input law of variance $`b^2`$ if $`x<0`$, that of variance $`a^2`$ otherwise, keeping the law throughout the block. Use fresh independent draws at the nodes, conditional on their prescribed laws. At an impossible prefix use either law. This is an ordinary distribution on deterministic feedback encoders.

In the experiment averaging over the trees, reveal only the true symbols as they are used, together with the message and past outputs. The centered increments are bounded martingale differences with the selected variance, by (6) and the common output law. The lower half of (18) applies. In particular

```math
  \Pr\{\log(\Lambda(J,Y^n)/Q_*^{\otimes n}(Y^n))\ge R+t_{\rm test}\}
       \ \ge\ F_{a,b}(s)-O_W(n^{-\gamma}\log^2(2n)).
```

For any fixed output string $`y^n`$ and each competitor, its likelihood ratio to $`Q_*^{\otimes n}`$ at that string has mean one over its independent tree: average each fresh node conditionally on its ancestors, since both prescribed laws induce $`Q_*`$. This also works if some transitions vanish, with the product then already zero. Thus the expected number of competitors reaching the threshold, conditional on the true message and output, is at most $`(M-1)e^{-R-t_{\rm test}}`$. By Markov's inequality the probability of at least d such competitors is at most $`e^{-t_{\rm test}}`$. Listing the d largest likelihoods proves the lower bound on average, hence for some fixed encoder. In particular switching only at the B deterministic boundaries is sufficient for this error bound.

Inverting (3) at a fixed level strictly between zero and one gives (4) for average error. At that quantile the derivative in (2) is strictly positive, also for $`a=0<b`$. To obtain maximal error use average error at most $`\varepsilon-n^{-\gamma}`$, retaining the messages whose individual errors are at most $`\varepsilon`$. Their fraction is at least $`n^{-\gamma}/\varepsilon`$. The extra loss in log size is $`O(\log n)`$, and the level change is within the error of (4). Conversely a maximal-error code meets the average-error constraint.

### 7. The case of zero upper variance

If $`C=0`$, the rows coincide and feedback transmits no information; the average probability of success is $`d/M`$. For $`C>0,\ b=0`$, any maximizing law gives a ratio of log exactly C on every used transition with positive probability, by (6) and zero variance. The random construction of §6 with this law alone gives average error $`O(n^{-2})`$ for $`d=1,\ M=\lfloor e^{nC-3\log n}\rfloor`$, by the same competitor bound. Expurgate as needed.

Conversely take $`R\ge nC+n^{1/2-1/48}`$. In (11) take $`B=1`$, so $`\xi=O_W((\log n/n)^{1/4})`$. By (14) and orthogonality the success probability is at most

```math
                     \frac{n\xi}{(n^{1/2-1/48}-t_{\rm test})^2}
                                  +O_W(n^{-3})=o(1).
```

This proves the remaining assertion of (4).

### 8. A strict difference between the variance intervals

Here is a channel with

```math
             0<\min_x v_x<a^2<b^2<\max_x v_x .
```

Start with the binary-output channel with rows $`(1,0),(1/2,1/2)`$. Its unique maximizing law puts masses $`3/5,2/5`$ on the two rows, giving output $`(4/5,1/5)`$. Both divergences are $`\log(5/4)`$, confirming optimality and uniqueness by the identity in (6). The two conditional variances are 0 and $`(\log 2)^2`$.

For a second channel use as rows all cyclic permutations of two ternary distributions

```math
       ((1-z)/2,(1-z)/2,z),\qquad (r,(1-r)/2,(1-r)/2)
```

of equal entropy, where z is sufficiently small and positive and $`1/3<r<1`$. Such an r exists by continuity and strict decrease of the second entropy on this interval. As z tends to zero the first entropy tends to $`\log 2`$, and the second parameter tends to the unique interior solution at that entropy. Thus the first variance of the log probabilities tends to zero but is positive for small positive z, while the second tends to a positive number. Write $`0<v_1<v_2`$ for these two variances. The maximizing output is uniform: all row entropies agree and uniform mixtures over either orbit attain it. Hence the variance interval of maximizing priors is $`[v_1,v_2]`$.

Use the product of these two channels. Mutual information is at most the sum of the marginal mutual informations by output entropy subadditivity, with equality for independent maximizing inputs. Consequently both input marginals in any maximizing law are maximizing, and the common output law is the product. Conditional variances add. Thus (1) is the interval

```math
        [v_1+(2/5)(\log2)^2,\quad v_2+(2/5)(\log2)^2],
```

while the individual row extremes give $`[v_1,v_2+(\log2)^2]`$. For example at $`R=nC+o(\sqrt n)`$ the profile at zero in (2) is strictly smaller with (1) than with these row extremes. Merely removing never-used symbols cannot explain the improvement: each of these symbols occurs in some maximizing input law.
