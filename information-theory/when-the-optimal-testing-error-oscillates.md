# When the optimal testing error oscillates
## Exact composite power at the critical hidden Gaussian mass

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim. Main input: [P, A periodic factor in the largest hidden Gaussian tail](a-periodic-factor-in-the-largest-hidden-gaussian-tail.md), including the proof of its Theorem 1. See also [U, The logarithmic power in a hidden Gaussian tail](the-logarithmic-power-in-a-hidden-gaussian-tail.md) for the strip calculation.*

> **导读**　前稿算的是：要求观测分布与正态分布非常接近时，隐均值的右尾最多能藏多少概率？这里改问直接的检验问题。给出 $`n`$ 个观测，已知备择至少有指定比例的异常隐均值。无论怎样设计算法，最小的误判风险是多少？
>
> 在精确的临界比例上，最优风险真的会随样本数振荡。一个固定参数例子里，第一类错误与最坏第二类错误之和沿一列样本数趋近 $`0.3173`$，沿另一列的极限则至少为 $`0.7940`$。两列使用同一条临界比例公式。这里的备择允许**整个**混合背景变化；结论是大样本极限，不是声称在常用样本规模上就能看到这个幅度。

### 1. Composite testing at the critical multiplier

Let $`0<\rho<1`$ and $`s=\sqrt{1-\rho}`$. For each $`n`$ we observe $`n`$ independent draws from the same law of
$$
               Y=X+s Z,\qquad Z\sim\gamma=\mathcal N(0,1),
$$
with the hidden variable $`X`$ independent of $`Z`$. Under the null $`X\sim\gamma_\rho=\mathcal N(0,\rho)`$, so $`Y\sim\gamma`$. Throughout, logs are natural and
$$
 \begin{gathered}
    h=\log n,\qquad L=1-\rho^2,\quad \tau=\tfrac12\operatorname{arcosh}(1/\rho),
       \quad M=1/(2\tau),\\
    x_1=\sqrt{2\rho M\sqrt L},\qquad x_2=x_1\cosh\tau,\qquad x_1<x<x_2,\\
      v=\operatorname{arcosh}(x/x_1),\qquad
          \lambda=v/(2\tau),\qquad\beta=(1-\lambda)/2,\\
      I(x)=\frac{x^2}{2\rho}
               -\frac{x\sqrt{x^2-x_1^2}-x_1^2 v}{2\rho\sqrt L}.
 \end{gathered}
$$
Fix $`a>0`$. The alternative family $`\mathcal A_n`$ consists of **all** mixing laws satisfying
$$
                \Pr(X\ge x\sqrt h)\ \ge\
                          a\, h^\beta e^{-h I(x)} .                   \tag{1}
$$
Under any such law the $`n`$ observations are still i.i.d.; there is no shared random center across the sample. We make no other assumption on the mixing law and impose no distance budget. The same results hold with point mass at $`x\sqrt h`$ in place of the tail, and with the further restriction $`|X|\le K\sqrt h`$ for any fixed $`K>4`$.

Allow randomized tests. For $`0<\alpha<1`$, let $`B_n(\alpha)`$ be the smallest worst type II error at type I error at most $`\alpha`$, using an infimum. Let $`R_n`$ be the infimum of the sum of type I and worst type II errors. Write $`\Phi`$ for the standard normal distribution function.

**Theorem 1.** Use the coefficient $`\mathcal P_c`$ of [P, (3)] with $`c`$ the chi-square **radius multiplier**, and define $`C(a,v,d)>0`$ by
$$
                  \mathcal P_{C(a,v,d)}(v,d)=a .
$$
Then for $`d_n=-\log n-\tfrac12\log\log n`$,
$$
 \boxed{\begin{split}
    B_n(\alpha)&=\Phi\big(\Phi^{-1}(1-\alpha)-C(a,v,d_n)\big)+o(1),\\
    R_n&=2\Phi\big(-C(a,v,d_n)/2\big)+o(1).
 \end{split}}                                                        \tag{2}
$$
The coefficient is continuous and periodic in $`d`$ with period $`4\tau`$, and has one and only one maximizing phase per period. Neither risk converges. Section 5 gives a quantitative separation and a fixed example.

The test achieving this bound may depend on $`n,\rho,x,a`$. No assertion of adaptive optimality is intended. For comparison on the critical power of **specified** sparse alternatives see [Ditzhaus and Janssen, §4.2, Proposition 4.7](https://arxiv.org/pdf/1709.07264), and for the classical heteroscedastic boundary see [Cai, Jeng and Jin, §2.1](https://academic.oup.com/jrsssb/article/73/5/629/7075000). In (1) the remainder of the mixture need not be a fixed null component. Both the least favorable distribution and the test must account for this freedom.

### 2. The inverse parameter and its phases

Recall from [P, §1] the function $`G(v)=1-e^{-2v}`$ and the positive weight
$$
               W(\theta)=\frac{\rho e^{2\tau}\sqrt{L/(2\pi)}}
                                {x_1|\sinh(\tau+i\theta)|}.
$$
Write $`\int_\theta`$ for the uniform mean on a full circle. Use finite Laurent sums $`A(\zeta)=\sum_k a_k e^{k\zeta}`$ with real coefficients, $`A(v)=1`$ and $`A(u),A(u+i\pi)\ge0`$ for $`0\le u\le\tau`$. With
$$
         X(A)=\int_\theta |A(i\theta)|,\qquad
         Y(A)=\left(\int_\theta W(\theta)|A(\tau+i\theta)|^2\right)^{1/2}
$$
the formula is
$$
     \mathcal P_c(v,d)=
       \sqrt{\pi M}\,G(v)e^{-\lambda d}
               \inf_A\{L^{1/4}X(A)+c e^{d/2}Y(A)\}.                  \tag{3}
$$
It is continuous and positive by [P], concave and nondecreasing in $`c`$ by inspection, and
$$
                  \mathcal P_c(v,d)=
                         c^{2\lambda}\mathcal P_1(v,d+2\log c).      \tag{4}
$$
Since $`\mathcal P_1`$ is positive, continuous and periodic, the limits as $`c`$ goes to zero and infinity are zero and infinity, uniformly in $`d`$. Concavity and unbounded increase imply strict increase. Thus the inverse exists and is continuous.

Let $`P_{\min}`$ be the minimum of $`\mathcal P_1(v,\cdot)`$ and let $`d_*`$ be its unique minimizing phase modulo $`4\tau`$ by [P, (29)]. From (4),
$$
   C_{\max}=(a/P_{\min})^{1/(2\lambda)},\qquad
        d_{\rm best}=d_*-2\log C_{\max}\pmod{4\tau}                   \tag{5}
$$
are the maximum of $`C`$ and its unique maximizing phase. The terminology refers to the best phase for detection. Because $`-d_n`$ is unbounded and successive increments tend to zero, every phase can be approached along integer sample sizes. It therefore suffices to prove (2) along any subsequence with phases converging modulo $`4\tau`$, say to $`d`$.

### 3. Simple lower bounds from a least favorable residual

Fix such a subsequence. We describe the precise part of [P] needed for a lower bound; a distance estimate alone would not determine the power. Take any $`c>C(a,v,d)`$. Maximize the mass at $`x\sqrt h`$ with support $`[-K\sqrt h,K\sqrt h]`$ and observed chi-square radius $`c/\sqrt n`$. By [P, Theorem 1] this puts a mass
$$
                  (\mathcal P_c(v,d)+o(1))h^\beta e^{-hI(x)}
$$
at the point, strictly sufficient for (1). The observed density relative to $`\gamma`$ of such a maximizer has the form
$$
          1+c f_n/\sqrt n,\qquad
                 E_\gamma f_n=0,\quad E_\gamma f_n^2=1,\qquad
          \int_{\{|f_n|>\epsilon\sqrt n\}} f_n^2\,d\gamma=o(1)
                            \quad\text{for each fixed }\epsilon>0.   \tag{6}
$$
In fact the constraint binds as in [P, §7], and the last assertion is exactly the convergence in $`f_n^2\,d\gamma`$-probability established there after (27): the normalized optimizer is approximated in the square norm by a function uniformly $`o(\sqrt n)`$ on a set carrying all but $`o(1)`$ of that mass. The subsequence argument in [P] suffices because each further subsequence admits such a refinement.

Here and below we use the following direct implication of (6). Under the null the product log likelihood ratio converges in distribution to $`\mathcal N(-c^2/2,c^2)`$. Indeed the linear term obeys the triangular-array central limit theorem, $`\max_{i\le n}|f_n(Y_i)|/\sqrt n\to0`$ in probability by the union bound and (6), and $`\sum_{i\le n}f_n(Y_i)^2/n\to1`$ in probability by truncating at $`\epsilon\sqrt n`$ and then sending $`\epsilon`$ to zero. For the latter the truncated average has variance at most $`\epsilon^2`$ and the omitted expected average tends to zero. Taylor expansion of $`\log(1+u)`$ has total remainder tending to zero in probability by the maximum and square sum bounds. Possible zeros of the likelihood occur with vanishing null probability. The product likelihood ratio has second moment $`(1+c^2/n)^n\le e^{c^2}`$, so change of measure gives $`\mathcal N(c^2/2,c^2)`$ for the log likelihood ratio under the alternative by exponential tilting of the limit.

By the simple likelihood ratio test, using null quantiles and randomization at ties if needed, these two limiting laws give minimum type II error at level $`\alpha`$ tending to $`\Phi(\Phi^{-1}(1-\alpha)-c)`$ and minimum sum tending to $`2\Phi(-c/2)`$. The limit distribution is continuous with strictly increasing distribution function, justifying the quantile limit. Both expressions lower-bound the respective composite liminf. Let $`c`$ decrease to $`C(a,v,d)`$.

### 4. Uniform tests: check the second moment as well

The alternative need not have the null variance for an optimal linear score. The following elementary observation lets us use a score without assuming this.

**Lemma 2.** Suppose for i.i.d. observations a real score $`U_n`$ has
$$
 \begin{gathered}
     E_0 U_n=0,\qquad \|U_n\|_\infty=o(1),\qquad
                \limsup n E_0 U_n^2\le D^2,\qquad 0<D<\infty,\\
          \liminf\ \inf_{P\in\mathcal A_n} n E_P U_n\ge cD
                                                 \quad(c>0).
 \end{gathered}                                                       \tag{7}
$$
The subscript $`0`$ denotes the one-observation null. Then composite $`\limsup B_n(\alpha)\le\Phi(\Phi^{-1}(1-\alpha)-c)`$ and $`\limsup R_n\le 2\Phi(-c/2)`$.

**Proof.** Pass to subsequences with $`n E_0 U_n^2\to D_0^2\le D^2`$. Besides the score sum $`S=\sum_i U_n(Y_i)`$ consider $`V=\sum_i U_n(Y_i)^2`$. Choose $`\epsilon_n\to0`$ with $`\|U_n\|_\infty=o(\epsilon_n)`$. Reject the null if
$$
                 |V-n E_0 U_n^2|>\epsilon_n .
$$
This has null cost tending to zero since $`\operatorname{Var}(V)\le\|U_n\|_\infty^2 E V`$ under every i.i.d. law. Moreover on any alternative sequence for which $`nE_P U_n^2`$ tends to infinity or to a finite value different from $`D_0^2`$, this extra rule rejects with probability tending to one, by the same variance bound.

If $`D_0>0`$ also reject for $`S>D_0\Phi^{-1}(1-\alpha)`$; under the null $`S\Rightarrow\mathcal N(0,D_0^2)`$ by the small sup norm. For the remaining alternatives, pass to subsequences with $`n E_P U_n^2\to D_0^2`$ and $`n E_P U_n\to b\in[cD,\infty]`$. If $`b=\infty`$, Chebyshev suffices. Otherwise $`n(E_P U_n)^2\to0`$ and the same central limit theorem for centered scores gives a normal limit with mean $`b`$ and variance $`D_0^2`$. Since $`b/D_0\ge c`$, its acceptance probability is at most the claimed bound in the limit. If $`D_0=0`$ use instead the fixed threshold $`cD/2`$, making both errors tend to zero by the second moment check and Chebyshev. These subsequence arguments are uniform in the alternatives by applying them to any purported violating sequence of laws. Exact null level at each $`n`$ can be obtained by decreasing the rejection probability by a vanishing amount when necessary (multiply by $`\alpha`$ divided by the actual size if it exceeds $`\alpha`$). For the sum bound choose $`\alpha=\Phi(-c/2)`$. $`\square`$

We apply the lemma with any $`0<c<C(a,v,d)`$, so $`\mathcal P_c(v,d)<a`$. By [P, §§4–6], there is a **fixed** choice of finitely many Hermite coefficients and positive increment in [P, (15)–(16)], giving $`A(v)>0`$ and a strengthened inner price $`\widetilde X`$ such that
$$
             \frac{a e^{\lambda d} A(v)}{\sqrt{\pi M}G(v)}
                        > L^{1/4}\widetilde X+c e^{d/2}Y(A).         \tag{8}
$$
Here $`A`$ need not be normalized to one, and $`\widetilde X`$ is the sum of the squared moduli of the coefficients of the factor plus the positive increment. The equality of the two infima in [P, §4] is used only to obtain this strict inequality. Choose the bounded representatives $`d'_n\to d`$ of $`d_n`$ so that $`h+\tfrac12\log h+d'_n`$ is a multiple of $`4\tau`$. For the corresponding capped test $`q_n`$ of [P, (21)], equations (10), (17), (20)–(21) there give
$$
 \begin{gathered}
     \|q_n\|_\infty=o(n),\qquad E_0 q_n=L^{1/4}\widetilde X+o(1),
                                  \quad
               \limsup \|q_n\|_{2,0}/\sqrt n\le e^{d/2}Y(A),\\
        E_P q_n\ge\frac{a e^{\lambda d} A(v)}{\sqrt{\pi M}G(v)}-o(1)
                                     \qquad(P\in\mathcal A_n).
 \end{gathered}                                                       \tag{9}
$$
The last inequality is a conditional lower bound integrated over the mixing law, using its mass in (1) and nonnegativity of the conditional test outside that tail. In particular (9) holds for every alternative, not only alternatives locally close to the null.

Take $`U_n=(q_n-E_0 q_n)/n`$ and $`D=e^{d/2}Y(A)>0`$. Equations (8)–(9) yield (7). Let $`c`$ increase to $`C(a,v,d)`$ to obtain the two upper bounds, completing (2).

### 5. A lower bound on the amplitude of the oscillation

Consider two phases half a period apart. We first quantify the difference of the single-observation prices; the risk statement will follow by inversion. Let $`P_i,P_o`$ be the normalized periodic Poisson densities of [P, §8] at $`v`$, with $`p=1-v/\tau`$, $`q=v/\tau`$ their boundary weights. Let $`E`$ denote integration with this harmonic probability on both circles, and $`E'`$ the corresponding probability at $`v+i\pi`$. Write $`R>1`$ for any bound with
$$
                     R^{-1}\le dE'/dE\le R .                          \tag{10}
$$
Such a bound exists by strict positivity and continuity. For fixed $`c>0`$, write $`d_c`$ for the minimizing phase of $`\mathcal P_c(v,\cdot)`$. Then
$$
     \boxed{\displaystyle
        \frac{\mathcal P_c(v,d_c+2\tau)}{\mathcal P_c(v,d_c)}
                          \ \ge\ \frac{R^2}{R^2-1}.}                 \tag{11}
$$

To prove this, use the equality construction of [P, §8] at the *wrong* phase $`d=d_c+2\tau`$. In its notation take the positive formal equality pair $`X_*,Y_*`$, satisfying the two scalar equalities there. Its normalized price is the minimum over all phases by [P, (29)]. The harmonic function $`U`$ with boundary values $`\log(X_* P_i)`$ and $`\log(Y_*\sqrt{P_o/W})`$ has $`U(v)=0`$. Its conjugate normalized to vanish at $`v`$ has full-period increment an **odd** multiple of $`2\pi`$ now, by [P, (28)–(30)]. Consequently $`E_*=\exp(U+i\widetilde U)`$ is periodic but its value at $`v+i\pi`$ is negative real. These statements follow since the difference of uniform boundary log means changed by $`-\tau`$ from the minimizing phase.

For an admissible polynomial $`A`$ normalized as in (3), $`B=A/E_*`$ is analytic and periodic, continuous up to the boundary, $`B(v)=1`$ and $`B(v+i\pi)\le0`$. Its harmonic absolute mean satisfies
$$
   E|B|\le p\,X(A)/X_*+q\,Y(A)/Y_*,
$$
by direct integration on the inner circle and Cauchy–Schwarz on the outer circle. The right side is exactly the ratio of its normalized price at this phase to the formal equality price, by $`Y_*/X_*=qL^{1/4}/(pc e^{d/2})`$. On the other hand $`E\Re B=1`$ and $`E'\Re B\le0`$, hence
$$
       0\ge E'\Re B=E'|B|-E'(|B|-\Re B)
                      \ge R^{-1}E|B|-R(E|B|-1).
$$
This gives (11) by taking the infimum.

Now put $`c=C_{\max}`$ of (5). Then $`d_c=d_{\rm best}`$, and $`\mathcal P_c(v,d_c)=a`$. Since $`\mathcal P_{c'}(v,d)\ge (c'/c)\mathcal P_c(v,d)`$ for $`0<c'\le c`$ by (3),
$$
            C(a,v,d_{\rm best}+2\tau)
                              \le (1-R^{-2}) C_{\max}.               \tag{12}
$$

**Example.** Take
$$
       \tau=8,\quad \rho=1/\cosh(16),\quad v=4,\quad x=x_1\cosh4,
                      \qquad a=2^{2\lambda}P_{\min}.
$$
These are all fixed parameters. Here $`C_{\max}=2`$. Both normalized harmonic densities are
$$
                1+2\sum_{k\ge1}\frac{\cos(k\theta)}{\cosh(k\tau/2)},
$$
by the Fourier formula [U, §3], or by solving the strip Dirichlet problem for each Fourier mode and normalizing the two equal boundary masses. Their deviation from one is at most $`4/(e^4-1)<4/53`$, so $`R=57/49`$ satisfies (10). Thus the sum risk in (2) has limit
$$
            2\Phi(-1)\simeq0.31731
$$
along phases tending to $`d_{\rm best}`$, and its limit along phases tending to $`d_{\rm best}+16`$ is at least
$$
            2\Phi(-848/3249)\simeq0.79409
$$
by (12). More generally at $`v=\tau/2`$ the same bound gives $`1-R^{-2}=O(e^{-\tau/2})`$ as $`\tau`$ increases. This comparison takes the sample-size limit for each fixed parameter set first. The numerical example uses very small fixed $`\rho`$ and no claim of rapid convergence is made.
