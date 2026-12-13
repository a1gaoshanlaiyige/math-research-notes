# A dense staircase for primitive weird pairs
## A cutoff law, its distribution, and the dimension of infinite overlap

> **导读。** 只数两枚不同奇素数各出现一次的原始怪数，并限制较大素数到较小素数整数倍的距离。加入数值上限后，每个整数倍都在一个固定的对数相位制造跳跃，跳点互异且稠密。第一支的两枚素数都靠近同一中心，存在二阶转折；其余各支是线性转折。极限分布有密度，可以直接把跨过某值的跳跃数出来。无限多跳跃重叠的值集是零测集，但豪斯多夫维数恰为 $3/7$。本文只处理指定的距离带，并不给整族的等价式。研究稿，未经外部同行评议。

### 1. Which integers are counted

A number is weird if its proper divisors have sum greater than the number, but no subset has sum equal to it. It is primitive weird if additionally no proper divisor is weird. Here we count
$$
 n=2^kpq,\qquad k\ge1,\quad p<q\ \text{odd primes},\qquad
 M=2^{k+1}-1,\quad P=\log M .
$$
Write
$$
 q=\ell p+\rho R,\qquad 0<R<p/2,\quad \rho=\pm1.
$$
The sign $+$ is allowed for all $\ell\ge1$ and $-$ for $\ell\ge2$. Choose fixed exponents
$$
       2/3-\eta<\alpha<\beta<32/45,\qquad d_0=\beta-\alpha ,
$$
where $\eta>0$ is the absolute constant of [the three-factor theorem][B], decreased if necessary to be at most $1/200$. Our count $W(N)$ is of primitive weird n as above with
$$
                         n\le N,\qquad M^\alpha\le R<M^\beta .
$$
Write $W(M,N)$ for the contribution of a single M. Put $X=N^{1/3}$ and $Z_N=(\log N)W(N)/X$. All logs without a subscript are natural.

Here are the main results. In these statements the phase space is $\mathbb R/\mathbb Z$.
Define
$$
 \begin{gathered}
 c_\ell=\frac{(\ell+1)^2}{2\ell},\quad b_\ell=\{\log_8 c_\ell\},
 \quad m_1=1,\quad m_\ell=2\quad(\ell\ge2),\\
 J_\ell=\frac{3 d_0 m_\ell}{2\ell(\ell+1)c_\ell^{1/3}},\qquad
 F(t)=\sum_{\ell\ge1}J_\ell\,2^{1-\{t-b_\ell\}} .                 \tag{1}
 \end{gathered}
$$
Braces denote fractional part. The function is right continuous, with jumps $J_\ell$ at distinct, dense points $b_\ell$.

**Cutoff theorem.** If $\{\log_8 N\}\to t$ off the jump set, $Z_N\to F(t)$. More generally for a given limiting phase t the set of all possible limits, even with N integral, is exactly
$$
                              [F(t-),F(t)] .
$$
At the jump itself use $N=\lfloor c_\ell 8^j\rfloor$, $j\to\infty$. The limit lies the fraction
$$
 \begin{cases}
   \big(\min(\beta,2/3)-\alpha\big)_+/d_0,&\ell=1,\\
   1/2,&\ell\ge2
 \end{cases}                                                       \tag{2}
$$
of the way up the jump. Sections 2–4 give uniform formulas including moving cutoffs, not just limits at each fixed phase.

**Distribution theorem.** Under logarithmic averaging over positive integers N, $Z_N$ has a limiting probability distribution supported on the entire interval $[v_-,v_+]$ from the infimum to the supremum of F. It has density
$$
 \frac{m(v)}{v\log2},\qquad
 m(v)=\#\{\ell:v\in I_\ell\},\qquad I_\ell=(F(b_\ell-),F(b_\ell)).   \tag{3}
$$
The density is essentially unbounded in every open subinterval of the support. In contrast, all its exponential moments as a function of v on the support are finite. More precisely let $\gamma_0$ be the positive solution of
$$
                     2^{-\gamma_0}+(3/7)^{\gamma_0}=1 .
$$
Then $\gamma_0<1$, and for $0<\nu<1/\gamma_0$ and $C>0$ we have
$$
                \int_{v_-}^{v_+}\exp(Cm(v)^\nu)\,dv<\infty .
$$
For the specified jump count m, the exceptional set $m(v)=\infty$ is a dense $G_\delta$ in the support, of Lebesgue measure zero and Hausdorff dimension $3/7$. Its $3/7$-dimensional measure is infinite on every open subinterval. This is about the intervals in (3), not arbitrary representatives of an almost-everywhere density.

The arithmetic input is the triangular law of [All resonances][R] extended to the above range using [the last-residue bound][W], [the three-factor theorem][B] and [the rectangle theorem][A]. The last three sections, on the distribution of the staircase, are independent of that input.

### 2. The product in a thin shell

Fix
$$
 M^\alpha\le U\le M^\beta,\quad H=M/U,\quad
                   1\le a_0<a_1\le2,\qquad a_0\le s=R/U<a_1.
$$
Use the following notation, as in [R, (3)][R]:
$$
 \begin{split}
 d&=p-M,\qquad Q(x)=M(x+1)/(x-M),\qquad D=Q(p)-q,\qquad \Delta=dD,\\
 P_\ell&=(1+1/\ell)M,\qquad u=|p-P_\ell|,\qquad
   w=\ell u D/M,\qquad E=\{\Delta/p\},\\
 z&=(\ell+1)(1-E)\quad(\rho=+1),\qquad
 z=(\ell+1)E-\ell\quad(\rho=-1).
 \end{split}
$$
Set $\mathcal T=\{(w,z):w,z>0,\ w+z<1\}$. To impose the cutoff use
$$
 \begin{gathered}
 F_\ell=P_\ell Q(P_\ell)=2 c_\ell M^2+(\ell+1)M,\qquad
 \xi_\ell=N/2^k-F_\ell,\qquad T=U^3/M^2,\\
 A_1=\max(U^2,M^2/U),\qquad A_\ell=MU\quad(\ell\ge2),\\
 G_{1,+}(s,w)=\frac{Ts^2/4-4w/s}{\max(1,T)},\qquad
 G_{\ell,\rho}(s,w)=\rho\,\frac{\ell-1}{\ell}s\quad(\ell\ge2).
 \end{gathered}                                                     \tag{4}
$$

**Shell formula.** For functions $f_{\ell,\rho}$ on $[1,2]\times\mathbb R^2$ of modulus and Lipschitz constant at most 1, and every fixed $A>0$, we have
$$
 \begin{split}
 &\frac1M\sum_{\rm shell}(\log p)(\log q)\,
        f_{\ell,\rho}(s,w,z)\,1_{\{2^kpq\le N\}}\\
 &\quad=\sum_{\ell,\rho}\frac1{\ell(\ell+1)}
      \int_{a_0}^{a_1}\frac{ds}{s}\iint_{\mathcal T}
      f_{\ell,\rho}(s,w,z)\,1_{\{G_{\ell,\rho}(s,w)\le\xi_\ell/A_\ell\}}
                 \,dw\,dz+O_{\alpha,\beta,A}(P^{-A}).              \tag{5}
 \end{split}
$$
The left sum is over the specified primitive weird pairs in the shell, before restricting by the outer band $[M^\alpha,M^\beta)$. All errors are uniform in N, in U and the endpoints, and in the functions.

**Proof.** First omit both cutoff indicators. We detail the changes needed to [R, (4)][R]. For $t=\lfloor\Delta/q\rfloor=0$ the elementary bound [R, (6)][R] costs $O(U\log M)$ pairs. For $t\ge1$ use [W, §2, (7)][W] at each fixed nearest integer. This gives $O(M/\ell^2)$ pairs **also below** $U=M^{2/3}$: the respective counts for d and for $\lfloor\Delta/p\rfloor$ given d are
$$
 \ll U/\ell^2+\min(U,H/\ell),\qquad \ll\min(U/\ell,H);
$$
the two choices together fix q if it exists. This replaces the estimate using $U/H^2$ in [R, §3][R]. Thus we may discard $t=0$ and $\ell>P^{A+6}$, since the primes are $O(M^2)$. The same truncation works for any bounded tests, with or without the cutoff.

On each remaining branch [R, (7)][R] gives $d\asymp M/\ell$, $D\ll\ell H$. In
$$
                   (M-\ell d)p=\rho dR+\Delta-M
$$
the last two terms relative to $dR$ are now $O(\ell H/U)$, power small. Thus $p=P_\ell-\rho u$, $u\asymp U/\ell^2$. All the power errors in [R, §4][R] remain power small: in particular $U/M,\ H/U$ are power small, and the phase scale $U^2/(M\ell^2)$ tends to infinity as a power. One can take a common saving $M^{-1/20}$. In the notation there
$$
      s_0=\ell(\ell+1)u/U=s+O(M^{-1/20}),\quad
      w\ll1,\qquad D=(\ell+1)H w/s_0 .                              \tag{6}
$$
The continuous area calculation [R, (10)–(15)][R] is unchanged. For the prime sampling at the two centres $P_\ell,(\ell+1)M$, with outer half lengths constant multiples of U, modulus $\ell+1$ and inner length $H P^{-100(A+10)}$, use [A, (1) and §6][A] together with [B, (1)][B]. The fixed strict exponent margins absorb all changes of centre by log powers and fixed multipliers. These give precisely the two local mean-square estimates with arbitrary powers of P saved in [R, §4][R], so the fibre estimates and spreading argument there finish the calculation without cutoff.

Next,
$$
 \begin{split}
  pQ(p)-F_\ell
   &=\rho(\ell^2-1)M u+\rho\ell^2u+
           \frac{\ell^3(1+1/M)u^2}{1-\rho\ell u/M}.
 \end{split}
$$
This follows by expanding $xQ(x)=M(x+M+1)+M^2(M+1)/(x-M)$. Subtract $pD$ and use (6). For $\ell\ge2$ only the first term survives on division by $MU$. For $\ell=1$ it vanishes; the two leading terms are $U^2s^2/4$ and $-4M^2w/(Us)$. Consequently on the retained branches
$$
             (pq-F_\ell)/A_\ell=G_{\ell,\rho}(s,w)+O(M^{-1/20}).
$$
The same argument applies with any fixed log power in the branch truncation. On the triangle the measure of a strip $|G_{\ell,\rho}-c|\le\delta$ is $O(\delta)$ uniformly in c. Use the s derivative for $\ell\ge2$ or $T\ge1$ and the w derivative for $\ell=1,T<1$. Smooth the indicators above and below on width $P^{-A-2}$, clipping w to a sufficiently large fixed bounded interval in the smoothing functions. The tests have Lipschitz cost $O(P^{A+2})$, paid by increasing the requested log saving in the formula without cutoff. The same bound for a strip majorant handles complex tests. This proves (5).

In particular for $\ell=1$ and test 1 the inner triangle integral is
$$
 \tfrac12\min(1,(1-v(s))_+)^2,\quad
 v(s)=\tfrac{s}{4}\left(\tfrac{Ts^2}{4}-
                        \tfrac{\xi_1\max(1,T)}{A_1}\right).
$$
This keeps the transition when $U$ is comparable to $M^{2/3}$.

### 3. Uniform summation

For $c\in[-\infty,\infty]$ write $I(c)=(\min(\beta,c)-\alpha)_+$, and set $\log_M 0=-\infty$. Define
$$
 \begin{split}
  c(\xi)&=\begin{cases}
     \max(2/3,(\log_M\xi)/2),&\xi>0,\\
     2/3,&\xi=0,\\
     \min(2/3,2-\log_M(-\xi)),&\xi<0 ,
  \end{cases}\\
  \Gamma_1&= I(c(\xi_1)),\\
  \Gamma_\ell&= d_0+\operatorname{sgn}(\xi_\ell)
                        I\big(\log_M(|\xi_\ell|/M)\big),\qquad \ell\ge2 .
 \end{split}                                                       \tag{7}
$$
In particular $0\le\Gamma_\ell\le m_\ell d_0$. Uniformly for real $N\ge2$,
$$
 \begin{split}
  W(M,N)&=\frac M{2P}\sum_{\ell\ge1}
          \frac{\Gamma_\ell}{\ell(\ell+1)}+O_{\alpha,\beta}(M/P^2),\\
  W(N)&=\sum_{\substack{M=2^{k+1}-1\le 2X\\ k\ge1}}
         \frac M{2\log M}\sum_{\ell\ge1}
          \frac{\Gamma_\ell}{\ell(\ell+1)}
          +O_{\alpha,\beta}\big(X/(\log N)^2\big).                    \tag{8}
 \end{split}
$$
The right sides include a numerical transition at each branch and layer. There is no presumption that (1) itself approximates all cutoffs uniformly.

To prove (8), remove log weights in (5) by the constant tests
$P^2/(\log P_\ell\log((\ell+1)M))$ as in [R, §5][R]. On the retained branches both primes are within $O(U)$ of their centres. Replacing the reciprocal log product by $P^{-2}$ in the main term costs $O(M/P^3)$ per shell, since $\sum \ell^{-2}\log(\ell+1)$ converges. Use dyadic shells, shortening the last one if needed. Writing $r=Us$ in the integrals, the accumulated error is $O(M/P^2)$, and the exponent interval has measure $d_0 P$ in $dr/r$.

For $\ell\ge2$ the cutoff in (5) now reads
$\rho(\ell-1)Mr/\ell\le\xi_\ell$. Summing the two sides and using that $(\ell-1)/\ell$ lies between $1/2$ and 1 gives logarithmic measure $P\Gamma_\ell+O(1)$ before the triangle area factor $1/2$.

For $\ell=1$ use
$$
                       r^2/4-4M^2w/r\le\xi_1 .                     \tag{9}
$$
If $\xi_1\ge0$, below $M^{2/3}$ the excluded triangle area is at most $O(r^3/M^2)$ and integrates to $O(1)$. Above $4M^{2/3}$ the left side of (9) is between fixed positive multiples of $r^2$, giving the cutoff at $\sqrt{\xi_1}$ with $O(1)$ error in logarithmic measure. The intervening factor four is harmless. If $\xi_1<0$, (9) is the condition
$$
                    w\ge r^3/(16M^2)+|\xi_1|r/(4M^2).
$$
Below $\min(M^{2/3},M^2/|\xi_1|)$ the right side costs only $O(1)$ after integration; beyond a factor four above that minimum nothing passes. This proves the term $P\Gamma_1/2+O(1)$ for either sign. These bounds are uniform even when the cutoffs are outside the band or at its ends.

Finally $p>M$ by [the elementary pair test][C]; hence $n>M^3/2$. The summed error follows by geometric growth of M, splitting at $\sqrt X$. This proves (8). Sending N to infinity on a fixed layer gives
$$
             W(M,\infty)=\frac{3d_0 M}{4\log M}+O(M/P^2).           \tag{10}
$$

### 4. Limiting phases

The phase points $b_\ell$ are dense, since $c_\ell\sim\ell/2$ and the successive ratios tend to one. They are distinct: a ratio $c_i/c_j$ equal to a power of 8 forces the same odd parts of i and j and also the same odd parts of $i+1,j+1$, by coprimality of numerator and denominator away from 2. If $i>j$, the first condition makes i even and the second then fails since $i+1$ is odd and larger than $j+1$.

The series (1) converges uniformly and has bounded variation, since $J_\ell\asymp\ell^{-7/3}$. Its jumps and one-sided values follow by uniform convergence. For any fixed $\ell$, the centre of the transition in N in a layer with $M=2^j-1$ is
$$
             2^{j-1} F_\ell = c_\ell 8^j+O_\ell(M^2).
$$
At a phase not at its jump, all the layers of this branch contributing at order X in the sum of their M's are, for large N, either fully in or fully out in (7). More precisely, one may first keep just $\delta X\le M\le 2 X$ and finitely many branches: the omitted terms in the normalized sum in (8) cost $O(\delta)+O(1/L)+o(1)$ for truncation at $\ell=L$, by the geometric sum and the uniform bound on $\Gamma_\ell$. On the retained terms, separation from the jump by a fixed positive phase distance gives $|\xi_\ell|\gg M^2$, which suffices for saturation in (7). Also $\log N/\log M\to3$ there.

The geometric sum of the $2^j$ below $Xc_\ell^{-1/3}$, starting at $j=2$, is
$$
          X c_\ell^{-1/3}\,2^{1-\{\log_8N-\log_8 c_\ell\}}+O(1),
$$
using the inclusive endpoint. Replacing $2^j$ by M costs $O(\log N)$. This proves the first limit of §1 away from the jumps, after removing the two truncations. At a limiting jump $b_\ell$ just one layer of this one branch may be partial. Its full weight tends to $J_\ell$, and the fraction used is $\Gamma_\ell/(m_\ell d_0)+o(1)$. The other contributions tend to $F(b_\ell-)$ by the same argument.

For $\ell\ge2$ take $\xi_\ell=\pm M^{1+c}$ with $\alpha\le c\le\beta$. This covers the two halves of the jump. For $\ell=1$ take $\xi_1=M^{2c}$ if $c\ge2/3$ and $\xi_1=-M^{2-c}$ if $c<2/3$. These choices give the full closed interval of fractions in the limit, with $N$ rounded to the nearest integer. They have $\xi_\ell=o(M^2)$, so the required limiting phase is unchanged. For the choice in (2), $\xi_\ell=O_\ell(M)$, giving exactly (2).

In particular the oscillation persists for bands lying strictly to one side of $2/3$ as well as for bands straddling it. If $W_{\rm all}(N)$ allows all R for this shape of n, (8) gives the unconditional lower bound
$$
  \liminf_{N\to\infty}\frac{\log N}{N^{1/3}} W_{\rm all}(N)
    \ \ge\ (2/45+\eta)\,\inf_t F(t)/d_0 .
$$
Here $F/d_0$ does not depend on the band. Indeed the lower limit for a fixed band is exactly $\inf F$ by the cutoff theorem, and one can expand the band after taking that limit. This infimum is strictly larger than $\sum J_\ell$ for F itself: the first two phase factors cannot both approach 1 on the same sequence.

### 5. Counting jumps instead of inverting the function

For continuous bounded $\phi$ the cutoff theorem gives
$$
 \begin{split}
 \lim_{T\to\infty}\frac1{\log T}\sum_{N\le T}\frac{\phi(Z_N)}{N}
     &=\int_0^1\phi(F(t))\,dt\\
     &=\frac1{\log2}\sum_{\ell\ge1}\int_{I_\ell}\phi(v)\,\frac{dv}{v}.
                                                                    \tag{11}
 \end{split}
$$
For the first equality integrate $\phi(Z_{\lfloor x\rfloor})\,dx/x$ on each interval $[8^j,8^{j+1})$. With $x=8^{j+t}$ apply bounded convergence, since the discontinuities form a countable set. Then average intervals; the change of weights to $1/N$ costs a bounded total error.

For the second equality truncate (1) at $\ell=L$, writing $F_L$ for the result and $I_{\ell,L}$ for its jump intervals. Between jumps $F_L'=-(\log2)F_L$. Integrate the derivative of a primitive of $\phi(v)/v$ composed with $F_L$ and add the jumps over a full period. This gives the identity for $F_L$; now pass to the limit by uniform convergence on the left and the summable bound $O_\phi(J_\ell)$ on the right. All values in these arguments are bounded above and bounded away from zero.

For each finite truncation, almost every level strictly between its infimum and supremum is crossed upwards by some jump: start below and end above it, avoiding the finitely many jump endpoints. Hence the corresponding measure dominates $dv/(v\log2)$ in that open interval. Test with nonnegative continuous functions of compact support in $(v_-,v_+)$ and take the limit. Thus the density in (3) is at least $1/(v\log2)$ almost everywhere on the entire interior, proving the support assertion.

In contrast, ordinary averages along a sequence with limiting cutoff phase t satisfy
$$
 \lim\frac1T\sum_{N\le T}\phi(Z_N)=
       \frac{\log 8}{1-1/8}\int_0^1\phi(F(u))8^{-\{t-u\}}\,du .
$$
This follows by integrating with $x=Tz,\ 0<z<1$, and grouping $\log_8 z$ by its integer part. Even the mean varies with t: the convolution kernel has no zero Fourier coefficients and F is not almost everywhere constant. One may take $\phi(v)=v$ on the bounded range.

### 6. The set of infinite overlap

For clarity, the derivative of F at almost every t is $-(\log2)F(t)$. Indeed on a lift of the circle, for $x<y\le x+1$,
$$
 F(y)-F(x)=\sum_{x<b_\ell\bmod1\le y} J_\ell
                             -(\log2)\int_x^y F(u)\,du .             \tag{12}
$$
Use the appropriate translates of the jump points in the interval. The identity follows first for finite sums and then in the limit. The cumulative sum of an atomic finite measure has derivative zero almost everywhere, by differentiation of measures. This gives the assertion and a fixed bound on that derivative wherever the formula holds.

Let $B_\ell$ be the ball of radius $J_\ell/4$ about the midpoint of $I_\ell$, and set $s=3/7$. There is a fixed constant C such that the balls with the same centres and radii $C(J_\ell/4)^s$ cover almost every v in the support infinitely often. In fact for every phase t there exist arbitrarily large $\ell$ with circular distance $|t-b_\ell|\ll 1/\ell$: choose $\ell$ so $c_\ell$ is nearest to $8^{j+t}$ as j grows, using the bounded gaps of $c_\ell$. At any t satisfying the derivative formula, $F(t)$ then differs from $F(b_\ell)$ by $O(1/\ell)$ with fixed implied constant once $\ell$ is sufficiently large depending on t. Moving to the midpoint costs $J_\ell/2$. This proves full measure for the image law; by (11) and the lower density bound it also proves full Lebesgue measure in the interior.

Apply [Beresnevich and Velani, Theorem 2][BV] in dimension one with gauge $f(r)=Cr^s$. To meet its full-line hypothesis one can append auxiliary balls outside the closed support: for each integer n cover the part of $[-n,n]$ at distance at least $1/n$ from the support by finitely many balls of radii at most $1/(3n)$ missing the support. These balls remain a cover of that part upon enlargement for large n; interleave the finite families with the original sequence. We have $r^{-1}f(r)$ monotone. The theorem yields infinite $s$-measure in every open subinterval of the interior for $\limsup B_\ell$, hence also for
$$
           \{v:m(v)=\infty\}=\bigcap_{L\ge1}\bigcup_{\ell>L} I_\ell .
$$
The reverse dimension bound follows from $\sum J_\ell^{s'}<\infty$ for every $s'>3/7$. This proves all assertions about this set, including density and nullity. In every open subinterval there is a point contained in arbitrarily many of the open jump intervals. Every finite set of those memberships persists on an open neighbourhood, proving essential unboundedness.

### 7. How many jumps can reach one value?

The last bound uses the precise positions $c_\ell$, not just the order of the jump sizes. Put $s_0=7/3$ in this section. On any circular arc of length $\delta\le1$ the total weight of jumps with $\ell>L$ is at most
$$
             C_0\big(\delta L^{1-s_0}+L^{-s_0}\big).              \tag{13}
$$
Indeed for $D<\ell\le2D$, $\log_8 c_\ell$ increases with spacing $\asymp 1/D$ over a bounded range. Sum $O((1+\delta D)D^{-s_0})$ over dyadic D. Enlarge $C_0$ also to have $J_\ell\le C_0\ell^{-s_0}$. In (12) the negative term has magnitude at least $c_0\delta$ for some $c_0>0$.

Fix $B>20C_0+1$. For a real v call an index a hit if
$$
                  \operatorname{dist}(v,I_\ell)\le B\ell^{-s_0}.
$$
Write $K(L)$ for the supremum over v of the number of hits up to L. We claim that, with fixed sufficiently large $D_1,D_2$,
$$
              K(L)\le K(D_1 L^{1/2})+K(D_2 L^{3/7})+1              \tag{14}
$$
for large L.

**Separation at large indices.** Two hits $D_1\sqrt L<j<i\le L$ have phase distance at least $c_1/L$ with some fixed $c_1>0$. To prove this suppose the distance is smaller, and let $r=8^k$ with $k\ge0$ chosen to line up the two phases. Then $r\asymp i/j$ and
$$
      \left|(i+2)-r(j+2)+1/i-r/j\right|\ll c_1\,i/L .
$$
Since $r/j\ll L/j^2$, taking $D_1$ large and $c_1$ small forces the integer $(i+2)-r(j+2)$ to vanish. Now $r\ge8$. On scaling the larger centre down, the two points are represented in the coordinate $2c$ by
$$
                       j+2+1/(ri),\qquad j+2+1/j.
$$
Thus the short arc from $b_i$ to $b_j$ has length $\delta\asymp j^{-2}$. No index $m<j$ has phase strictly in that arc: after scaling up by an integral power of 8, the fractional part of $m+2+1/m$ so scaled is either zero or at least $1/m$. By (13) the internal jumps have total size
$O(\delta j^{1-s_0}+j^{-s_0})=o(\delta)$. But the values $F(b_i)$ and $F(b_j-)$ are each within $(B+C_0)j^{-s_0}=o(\delta)$ of v. This contradicts (12), proving separation.

**A return needs a smaller hit.** Put $\Lambda=D_2 L^{3/7}$. Order the hits above $D_1\sqrt L$ through L by phase in $[0,1)$. Each gap between successive ones has length $\delta\ge c_1/L$. If it contains no jump with index $\le\Lambda$, (12) and (13) give a drop from the value just after the first hit to just before the next of at least $c_0\delta/2$, by choosing $D_2$ large and then L large. This is impossible since both values are within $O_B(L^{-7/6})$ of v.

In fact some intervening jump with index $\le\Lambda$ must itself be a hit. On every subarc with no such small index in its interior, (12) and (13) bound the net increase, excluding endpoint jumps, by $C_0\Lambda^{-s_0}$. If none of the intervening small indices is a hit, each of their closed jump intervals is either wholly below $v-B\Lambda^{-s_0}$ or wholly above $v+B\Lambda^{-s_0}$. The first must be below, since the starting error is $o(\Lambda^{-s_0})$. Inductively all must be below, precluding the final return to within $o(\Lambda^{-s_0})$ of v. As the gaps are disjoint this proves (14).

For any $\gamma>\gamma_0$, (14) gives $K(L)\ll_\gamma (1+\log L)^\gamma$ by induction: the sum of the limiting ratios for the two smaller arguments is strictly below one. Thus
$$
      |\{v:m(v)>C_\gamma(1+\log L)^\gamma\}|
                  \le\sum_{\ell>L} J_\ell\ll L^{-4/3}.
$$
Taking $\gamma_0<\gamma<1/\nu$ proves the exponential integrability claimed in §1. $\square$

[R]: all-resonances-of-a-primitive-weird-pair.md
[W]: separating-the-last-residue-of-a-primitive-weird-pair.md
[C]: counting-two-prime-primitive-weird-numbers.md
[B]: crossing-the-balanced-three-factor-range.md
[A]: averaging-the-aliases-of-a-multiplicative-rectangle.md
[BV]: https://arxiv.org/pdf/math/0412141#page=7
