# All rational locks of a reciprocal grid phase
## Exponential action, logarithmic release and the effect of optimizing two weights

*Research draft. All results concern the local periodic action or the limiting fourth-order profiles. In particular a plateau of the limiting response is not asserted to be an exact plateau at any fixed grid spacing. Not externally reviewed or formally verified.*

> **导读**　两把共享网格的四阶代价里，有一个周期为二的相位。把相位当作控制量，问最省代价的平均步长是多少。每一个有理步长，不管分母多大，都能在一段非空区间里保持不动。越过区间的端点，步长的变化约是距离对数的倒数。这里连双对数校正也能定下来。
>
> 再把两项权重调到最优，会发生一件不同的事：每段锁区按同一比例缩短，离开时的斜率变成有限值，新的代价函数一阶导数 Lipschitz。局部二次近似在锁区内完全准确，在另一侧却差一个指数小量。证明中用到一处算术性质：弹性常数里的一项对数排除了所有有限周期的退化临界点。

### 1. The action and the two profiles

We use a circle of length **two**, and write $`d_2(x)=\operatorname{dist}(x,2\mathbb Z)`$. Let $`K>0`$, W twice continuously differentiable of period two, and put

```math
 \begin{split}
 \Lambda(\theta)&=\inf_{n\ge1,\ x_n=x_0}
  \frac1n\sum_{i=0}^{n-1}
       \{K d_2(x_{i+1}-x_i-\theta)^2+W(x_i)\},\\
 {\cal M}(\omega)&=\min_\theta\{P(\theta-\omega)^2-\Lambda(\theta)\},
                  \qquad P>K,\qquad \zeta=K/P.                    \tag{1}
 \end{split}
```

For the reciprocal phase of [G, A reciprocal phase in the fourth-order cost of two grids](a-reciprocal-phase-in-the-fourth-order-cost-of-two-grids.md), take any odd $`k=2\delta+1\ge3`$ and

```math
 \begin{gathered}
 C=\frac{12}{k(k-1)(3k-1)},\qquad
 \lambda=\frac{C^2(k^2-1)^2}{12},\qquad
 K^{-1}=\frac1{\sqrt\lambda}
    \log\frac{1+\sqrt\lambda/2}{1-\sqrt\lambda/2},\\
 c=\frac{k-1}{2k},\qquad W=C(-1)^\delta D,\qquad
 D(0)=0,\quad D'(0)=2c(1-c),\\
 D''(x)=-4\min(x,c,1-x)\quad(0\le x\le1),\qquad D(x+1)=-D(x).
                                                                    \tag{2}
 \end{gathered}
```

Indeed, K here is $`K_h`$ of [G], by integrating the reciprocal quadratic in [G, (2)]; W is $`CV`$ there by [G, §10]. Take

```math
          P=\min\{{\cal P}(A,H): b(A,H)=1\}.
```

Here $`{\cal P},b`$ are the quadratic and linear forms of [G, (2)]. The coefficient of A in b is positive and $`{\cal P}>K b^2`$ away from zero by the last paragraph of [G, §9]. Thus the second formula of (1) is exactly [G, (5)] by minimizing at fixed b. Only this interpretation and §8 below use [G].

For a rational speed $`v=2p/q`$, $`p\in\mathbb Z,\ q\ge1,\ (p,q)=1`$, set

```math
 \beta(v)=\min_{x_q=x_0+2p}\frac1q\sum_{i<q}
           \{K(x_{i+1}-x_i)^2+W(x_i)\},                           \tag{3}
```

where sums start at zero. This extends to a continuous convex function on the real line. The optimal speed $`R(\theta)`$ is the minimizer of

```math
                    \beta(v)-2K\theta v+K\theta^2 .                \tag{4}
```

We will prove that it is unique and the value is $`\Lambda(\theta)`$. Irrational minimizing speeds are allowed and need not be attained by finite cycles in (1).

**Theorem 1 (all rational locks).** Suppose W is piecewise polynomial of degree at most three, with finitely many pieces per period and a genuine cubic piece. The function R is continuous, nondecreasing, onto, and $`R(\theta+2)=R(\theta)+2`$. Its nontrivial level intervals are exactly those of rational speed. Their lengths satisfy

```math
 \frac{c_0}{q^3\sinh(q\gamma)}\le |R^{-1}(2p/q)|\le \frac2q,\qquad
           \cosh\gamma=1+\frac{\|W''\|_\infty}{4K},                \tag{5}
```

with $`c_0>0`$ independent of p and q. Their interiors make a dense open set. In particular R and $`\Lambda'`$ have uniform modulus $`O(1/\log(1/h))`$ at separation h tending to zero. No assertion of full Lebesgue measure of the open set is needed.

**Theorem 2 (release).** For (2), fix any one rational speed $`v=2p/q`$. At either endpoint $`\theta_0`$ of its lock, take $`\epsilon=1`$ at the right and $`-1`$ at the left. There is a positive number $`A_v`$, the same on both sides, such that, as $`h\downarrow0`$,

```math
 \begin{split}
 \beta(v+\epsilon h)-\beta(v)-\epsilon h\beta'_\epsilon(v)
                                  &\asymp h\exp(-A_v/h),\\
 \epsilon\{R(\theta_0+\epsilon h)-v\}
                   &=\frac{A_v}{\log(1/h)+\log\log(1/h)+O(1)} .
 \end{split}                                                       \tag{6}
```

Here and below endpoint estimates may depend on the chosen rational. If a ranges over **all** distinct starting sites modulo two of the minimizers in (3), and $`e^{\ell_a}>1`$ is the expanding multiplier of the q-step orbit there, then

```math
                   A_v=\frac{2}{q\sum_a 1/\ell_a}.                 \tag{7}
```

This counts the q sites even when they belong to just one orbit. For example $`A_0=2\operatorname{arcosh}(1+Cc/K)`$. In particular the logarithmic modulus in Theorem 1 cannot in general be improved in order, and $`\Lambda'`$ for (2) is not Hölder of any positive order at either endpoint of any lock.

**Theorem 3 (after adjustment).** In (1) the optimum $`\theta=\theta(\omega)`$ is unique. The adjusted speed $`R(\theta(\omega))`$ has the same locks in the same order, with all widths multiplied by $`1-\zeta`$. It is Lipschitz and the complement of the open locks in each period has measure at least $`2\zeta`$. The profile $`{\cal M}`$ is $`C^{1,1}`$. For (2), at the corresponding endpoint $`\omega_0`$, put
$`L(x)={\cal M}(\omega_0)+{\cal M}'(\omega_0)x`$. For all sufficiently small $`h>0`$,

```math
 \begin{split}
 {\cal M}(\omega_0-\epsilon h)&=L(-\epsilon h)-K h^2/(1-\zeta),\\
 L(\epsilon h)+P h^2-{\cal M}(\omega_0+\epsilon h)
                          &\asymp h\exp(-\zeta A_v/h).             \tag{8}
 \end{split}
```

Thus the two one-sided second derivatives at each such endpoint are different.

The setting of (3) is the classical Frenkel–Kontorova action. For background on the Mather function, its strict convexity, differentiability at irrationals and rational foliation criterion see [Carminati, Marmi, Sauzin and Sorrentino, §2, after Definition 2.5](https://arpi.unipi.it/retrieve/e21d1061-8d1f-4b74-9d58-941f7294e584/CMSS_revision.pdf#page=6). On the relation of exponentially small changes of action to return multipliers in the different setting of generic billiards compare [Huang, Kaloshin and Sorrentino, §5, Theorem 15](https://archive.ymsc.tsinghua.edu.cn/pacm_download/335/9075-Huang-Kaloshin-Sorrentino-Billiards_revision2.pdf#page=13). Here we prove the estimates directly, including the elementary convexity facts. We do not assume uniqueness of the periodic orbit, transverse intersections, or genericity of (2).

### 2. Block action and a supporting slope

For fixed p,q as in (3), let

```math
 h(x,y)=\min_{z_0=x,\ z_q=y+2p}
       \sum_{i<q}\{K(z_{i+1}-z_i)^2+W(z_i)\},\quad
 F(x)=h(x,x),\qquad e=\min F.
```

These functions are locally Lipschitz: on compact sets of endpoints, bounded cost bounds every step, minima exist, and we can vary the endpoints alone in a minimizing path. They are invariant under translation of all arguments by two. On one period the minimizing intermediates for the diagonal case can be chosen in increasing order as x increases. More generally two minimizing paths whose two ends are weakly ordered in the same direction, at least one strictly, have all intermediates strictly ordered. To see this, take pointwise minimum and maximum. The sum of actions cannot increase and would strictly decrease across a strict interchange, by the square of the step. Thus the two ordered paths minimize too. At an interior contact, their Euler equations force both adjacent sites to coincide, and hence both endpoints. This proves the assertion. For q equal to one there are no intermediates.

Choose a diagonal minimizer at each s, periodically by translation; all intermediate coordinates are monotone, hence measurable. Set

```math
       g(s)=2K(s+2p-z_{q-1}),\qquad \bar g=\tfrac12\int_0^2g(s)\,ds,
       \qquad \gamma_q=2K\frac{\sinh\gamma}{\sinh(q\gamma)}
                                                                    \tag{9}
```

using the chosen path, and the continuous convention $`2K/q`$ at $`\gamma=0`$. For paths ending at the same point with left endpoints $`x<x'`$, the differences $`d_i`$ satisfy

```math
 d_{i-1}+d_{i+1}\le 2\cosh(\gamma)d_i,\qquad d_0=x'-x,\quad d_q=0.
```

By the discrete minimum principle they dominate
$`d_0\sinh((q-i)\gamma)/\sinh(q\gamma)`$; the linear comparison works at zero. The same estimate holds backwards for equal starts.

For fixed x, at differentiability points in y, $`h_2(x,y)`$ is the last momentum of **any** minimizing path, by varying the endpoint in that path. The analogous statement at the start uses $`2K(x-z_1)+W'(x)`$. Comparing paths to a common end and integrating proves

```math
 \begin{split}
 J(x,y)&:=h(x,y)-e-\int_x^y g(s)\,ds
               \ \ge\ F(x)-e+\tfrac12\gamma_q (y-x)^2,\\
 h(a,d)+h(b,c)-h(a,c)-h(b,d)&\ge \gamma_q(b-a)(d-c)
                                  \quad(a<b,\ c<d).               \tag{10}
 \end{split}
```

For example $`h_2(x,s)\ge g(s)+\gamma_q(s-x)`$ for almost every $`s>x`$, with the reverse inequality for $`s<x`$. No differentiability of h along the diagonal is required.

Take a cycle of length $`Nq`$, lift it to the line with net displacement $`2pN+2z`$, and subtract $`2p\,i`$ from the site at time $`iq`$. The block sites so obtained end $`2z`$ above their start. The exact minimum for specified block sites is their sum of h costs. Consequently the total action is at least $`Ne+2z\bar g`$. At $`z=0`$ repetition gives equality, so (3) holds for unreduced fractions too. Repeating arbitrary cycles to a common length proves
$`\beta(u)\ge\beta(v)+\bar g(u-v)`$ on the rationals. The supremum of these supporting lines equals (3) there, is finite everywhere by interpolation between rationals, and gives the claimed convex extension. It lies between $`Kv^2+\min W`$ and $`Kv^2+\max W`$, by Cauchy–Schwarz and constant steps.

Lifting each edge in (1) to realize its distance square, or reducing a real path modulo two, identifies its infimum with the infimum of (4) over rational speeds, hence the minimum over all real speeds. We also have

```math
            \beta(v+2)=\beta(v)+4K v+4K
```

by adding two to every step.

### 3. A cubic obstruction on every interval of fixed itinerary

Assume the hypothesis of Theorem 1. In the space of q sites let $`\mathscr A`$ be the full action in (3), before division by q and with $`x_q=x_0+2p`$. Its Hessian has operator norm at most $`B=8K+\|W''\|_\infty`$, independently of q. A step of size $`1/B`$ against the gradient gives

```math
            |\nabla\mathscr A(z)|^2\le 2B(\mathscr A(z)-e).
                                                                    \tag{11}
```

In particular at differentiability points of F the derivative is the zeroth component of that gradient at any pinned minimizer. It follows that $`\sqrt{F-e}`$ is Lipschitz with constant $`\sqrt{B/2}`$, by first adding a positive constant under the root.

Fix a closed subinterval of length $`0<L\le1`$ inside a true cubic piece of W. Partition it, apart from finitely many endpoints, into at most $`C_1q`$ open intervals on which **each** chosen coordinate lies in one polynomial piece. Indeed every coordinate is increasing by §2 and ranges over at most two by translation. Crossing a break by a jump costs at most one cut, and a jump within a piece requires none.

On an interval of length l in this partition let $`\Delta`$ be the maximum of $`F-e`$ on its closed middle half. We claim $`\Delta\ge c_2 l^4`$. Take differentiability points x,y in the first and last quarters of that middle half with
$`F'(x)\le 9\Delta/l,\ F'(y)\ge-9\Delta/l`$, by integration. If $`\Delta=0`$ take any such differentiability points. Join the two pinned minimizers by a straight chord. Its action is a polynomial in the chord parameter of degree at most three, since every pair of corresponding coordinates stays in a common piece. The derivative at each end is $`y-x`$ times the corresponding derivative of F, by the interior Euler equations. Its midpoint action is the average of the two endpoint actions plus one eighth of the difference of these derivatives (left minus right). It is therefore at most $`e+4\Delta`$. Apply (11) at both ends and the midpoint. The zeroth component of the gradient at the midpoint differs from the mean at the ends in absolute value by

```math
                      |W'''(x)|(y-x)^2/8 ,
```

since all elastic terms in the gradient are affine. This proves the claim.

In each interval select a point of the middle half attaining the maximum just used. Repeat the selected set with period two. Around each selected point take a window of radius $`c_3 l^2`$, contained in its own interval, on which $`F-e\ge c_2 l^4/4`$, by the Lipschitz estimate; choose $`c_3`$ fixed small enough. For an edge from x to y charge every selected point passed, counting the right but not the left end of the unoriented interval. We have

```math
             J(x,y)\ \ge\ c_4\gamma_q
                     \sum_{\text{passed points}} l^4 .             \tag{12}
```

In fact, points for which $`|y-x|\ge c_3l^2`$ have disjoint windows contained in the segment expanded on both sides by its length, hence the sum of their squared radii is at most a constant times $`(y-x)^2`$. For any other point x lies within its window, there is at most one, and we use the first term of (10) and $`\gamma_q\le2K`$.

Apply (12) along the blocks of §2. Each kind of selected point must be passed at least $`|z|`$ times, by signed counting. Also $`\sum l^4\ge L^4/(C_1q)^3`$ per period. We obtain for every real u

```math
       \beta(u)\ge\beta(v)+\bar g(u-v)
                            +c_5\gamma_q q^{-3}|u-v| .             \tag{13}
```

Here the factor one half from $`2z=Nq(u-v)`$ is included in $`c_5`$. Thus every rational is a corner with the asserted quantitative lower bound after division of the subgradient width by $`2K`$. In particular $`\beta`$ has no affine interval and is strictly convex.

### 4. Splitting at two close sites

For any minimizing cycle in (3), extend the path to the integers with its prescribed displacement every q sites. The path and any of its shifts by an integer number of sites and an even vertical translation are ordered: they are equal everywhere or strictly ordered everywhere. Indeed the min-max argument of §2 works with periodic boundary conditions, and a single contact of the ordered paths propagates by the Euler equations. Apply this also to unreduced periods.

Take Farey neighbors $`a/b<c/d`$, with $`bc-ad=1,\ b,d>0`$. Write $`p=a+c,\ q=b+d`$, and set $`v_-=2a/b,\ v_+=2c/d,\ v=2p/q`$. For a minimizer at v define $`d_i=x_{i+b}-x_i-2a`$. These are all positive since their sum over q sites is two. Split the path starting at i into two parts of lengths b and d, changing only the last site of the first part by $`-d_i`$ and only the last site of the second by $`+d_i`$; **do not** change the starting site of either part. This makes valid cycles at the two neighboring speeds. No potential value changes. The two old final steps differ by $`d_i-d_{i-1}`$, so

```math
 0\le b\beta(v_-)+d\beta(v_+)-q\beta(v)
                \le 2K\min_i d_i d_{i-1}\le 8K/q^2 .              \tag{14}
```

The last bound uses a pair with sum at most $`4/q`$.

For any $`s\in[v_-,v_+]`$ the left side of (14) is at least

```math
        (\beta'_+(s)-\beta'_-(s))\min\{b(s-v_-),d(v_+-s)\},
```

as follows by subtracting the corner function
$`(\beta'_+(s)-\beta'_-(s))(x-s)_+`$, leaving a convex function. At $`s=v`$ the minimum is $`2/q`$, and every reduced fraction with $`q>1`$ occurs as such a mediant (solve $`bp\equiv1\bmod q,\ 1\le b<q`$). For $`q=1`$ use the translation rule at the end of §2. This proves the upper width bound.

For irrational s, bracket $`s/2`$ by two consecutive integers, insert the mediant and continue in the half containing $`s/2`$. At each step the pair
$`(b(s-v_-),d(v_+-s))`$ consists of two positive numbers with irrational ratio. The larger is replaced by the difference. Infinitely often the ratio lies in $`[1/2,2]`$, since otherwise one number would eventually stay larger while being decreased by the same positive amount. At those steps the minimum is at least $`1/q`$, by multiplying the pair by d and b respectively and adding, which gives two. As q tends to infinity (14) rules out any corner at s.

By strict convexity and coercivity, (4) has a unique minimizing speed. Its graph is given by $`2K\theta\in\partial\beta(R(\theta))`$, so R is continuous, nondecreasing and onto, with the stated translation law, and

```math
                        \Lambda'(\theta)=2K(\theta-R(\theta)).     \tag{15}
```

For continuity one may take subsequences of minimizers; for the derivative use the old and new minimizers as trials in the two directions. The locks now follow from (13)–(14); every open interval is either constant in speed or contains a full lock in its interior. For the modulus, two speeds differing by more than $`2/Q`$ straddle an intermediate $`2j/Q`$ and hence an entire lock of width at least $`c_0/(Q^3\sinh(Q\gamma))`$. Take $`Q=\lfloor\log(1/h)/(2\gamma)\rfloor`$ for small h. This proves Theorem 1.

### 5. Why no periodic minimum of (2) is degenerate

Fix p,q. The diagonal minima of h, counted modulo two, are the starting sites of the cycles minimizing (3). There is a unique such cycle at each of these sites by the ordering argument of §4. We first prove they are finite in number and nondegenerate, without a genericity hypothesis.

In (2), $`\lambda`$ is rational with $`0<\sqrt\lambda/2<1`$, so K is transcendental: a nonzero logarithm of an algebraic number is transcendental by [Lindemann's theorem, for instance Corollary 74.25 and Examples 74.26(2)](https://www.math.ucla.edu/~rse/algebra_book.pdf#page=449). Each polynomial piece of W has algebraic coefficients. Its derivative polynomial has degree one or two and simple roots, including as a polynomial on the entire line. Indeed on $`[-c,c]`$ the derivative of D is $`2c(1-c)-2x^2`$, and the next piece through $`1/2`$ has nonzero constant second derivative. Reflections and sign changes give the rest. The actual breakpoints are algebraic and neither incident derivative vanishes there.

For any assignment of q pieces, including their translations on the line, use a parameter Z in place of K. The critical equations are

```math
          P_i(x_i)+2Z(2x_i-x_{i-1}-x_{i+1})=0,\qquad
           x_{i+q}=x_i+2p ,                                       \tag{16}
```

with $`P_i`$ the assigned derivative polynomial. Indices in the two neighbor terms may coincide. We show that at $`Z=K`$ every solution has invertible Jacobian and no coordinate is an endpoint of its assigned piece.

First eliminate the variables with linear $`P_i`$ by their linear equations. The pivot determinant is nonzero at $`Z=0`$. The eliminated variables are affine in the others with coefficients rational in Z over the algebraic numbers and regular at zero. In the remaining equations each square $`x_i^2`$ can now be replaced by an affine expression with such coefficients. To see the nonvanishing assertion, let U denote either the full Jacobian determinant or the difference of a site from an assigned endpoint, substituting the eliminated variables. For every square-free monomial m in the surviving variables, reduce $`mU`$ by successive replacements to a linear combination of square-free monomials. Each replacement decreases total degree in the affected term. Use the same rule throughout; uniqueness of the reduction is not needed.

The square matrix of coefficients is invertible at zero. Indeed at zero the solutions are a Cartesian product of the simple roots of the remaining quadratic polynomials, with the eliminated coordinates fixed. Evaluation of square-free monomials at those points is a tensor product of invertible two-point matrices. At each point U is nonzero; for the endpoint test this uses the nonvanishing incident derivative. Thus multiplication by U on the evaluations is invertible, which proves the assertion about the coefficient matrix, including the empty product case. Its determinant stays nonzero at the transcendental number K, as do all denominators. A solution with $`U=0`$ would give a kernel vector of evaluations with constant entry one, a contradiction.

At a minimum it follows that the full Hessian is positive definite and the orbit avoids the breakpoints. With $`x_0`$ taken in a compact fundamental interval the minimizers form a compact set, so isolation implies finiteness. For each starting site a the fixed-endpoint minimizer defining $`h(a,a)`$ has invertible interior Hessian, a principal submatrix. By the implicit function theorem and compactness, near $`(a,a)`$ all minimizers follow one analytic branch; for $`q=1`$ this is immediate. Put

```math
 B_a=-h_{12}(a,a)\ge\gamma_q,\qquad
 2\cosh\ell_a=\frac{h_{11}(a,a)+h_{22}(a,a)}{B_a}>2 .             \tag{17}
```

The strict inequality holds since $`F''(a)>0`$, by minimizing the positive definite second variation over the intermediate sites. The local equation of three successive block coordinates is

```math
                  h_2(x,y)+h_1(y,z)=0 .
```

It gives an analytic invertible map from $`(x,y)`$ to $`(y,z)`$ near $`(a,a)`$, with eigenvalues $`e^{\pm\ell_a}`$ by linearization. This is the q-step recurrence in coordinates consisting of two successive block sites: the mixed derivative in (17) allows use of the initial momentum in place of the second site. In particular, on any globally minimizing path of concatenated blocks, a pair sufficiently near $`(a,a)`$ forces the next and preceding pair to be given by this local map and its inverse. Indeed the intermediate path of that block is unique, and the one-step Euler equation determines the full continuation from its last two or first two sites, also for $`q=1`$.

### 6. The price of one extra turn

We prove a general assertion for (3). It only needs finitely many minimizing sites modulo two, with h analytic near their diagonal pairs and (17) strict, together with uniqueness and continuation as above. None of the estimates in this section require transverse intersections or uniqueness of a connecting orbit.

Fix $`\epsilon=\pm1`$, set $`T_*=\sum_a1/\ell_a`$, and define

```math
 E_N=\min_{x_N=x_0+2\epsilon}\sum_{i<N}J(x_i,x_{i+1})
     =Nq\{\beta(v+2\epsilon/(Nq))-\beta(v)\}-2\epsilon\bar g .
                                                                    \tag{18}
```

The equality follows by undoing the block translations. By convexity these numbers decrease to $`E_\infty=2\epsilon(\beta'_\epsilon(v)-\bar g)`$. We claim

```math
                   E_N-E_\infty\asymp\exp(-N/T_*).                 \tag{19}
```

**Lower bound.** A minimizing path in (18), continued by translation, is strictly monotone in the direction $`\epsilon`$, by comparing its original lift to its q-step translate with $`2p`$ subtracted, as in §4. For each minimizing site a modulo two it has a crossing step x to y straddling a lift of a, possibly with equality at one end. Write $`d_a=\max(|x-a|,|y-a|)`$ using this lift. Then

```math
                          E_N-E_{N+1}\ge c_6 d_a^2                 \tag{20}
```

for a constant independent of N. To prove this, insert a as a new site. By (10) and $`h(a,a)=e`$ the improvement is at least $`\gamma_q|x-a||y-a|`$; the integrals of g telescope. This suffices when the two distances are comparable.

For clarity suppose $`x\le a\le y`$ and $`|x-a|\le\tau|y-a|`$, with $`\tau>0`$ sufficiently small. The step is at most two, so $`(x,a)`$ lies in the smooth neighborhood. For the change in $`h(x,z)+h(z,y)`$ at $`z=a`$, hold any minimizing intermediate paths fixed. The derivative of the first cost is within $`O(\tau |y-a|)`$ of $`h_2(a,a)`$. The derivative of the second is at most $`h_1(a,a)-\gamma_q |y-a|`$, by the backward comparison in §2 applied at the common start. Thus their sum is at most $`-\gamma_q |y-a|/2`$, since $`F'(a)=0`$. The second derivative for these trials is bounded in terms of K and W. A sufficiently small fixed multiple of $`y-a`$ as the shift of z therefore gains at least a constant times $`|y-a|^2`$ more. For the other unequal case use the same last-momentum comparison at a common end, and shift toward x. If $`y\le a\le x`$ all derivative inequalities reverse, with the shift still toward the farther endpoint. This proves (20).

Let $`\Delta_N=E_N-E_\infty`$. By (20) every crossing pair is within $`O(\sqrt{\Delta_N})`$ of its corresponding diagonal minimum; in particular $`\Delta_N>0`$. Both forwards and backwards, the number of steps to exit a small neighborhood of $`(a,a)`$ from such a pair is at least

```math
                  \ell_a^{-1}\log(1/\sqrt{\Delta_N})-O(1).
```

Indeed in an eigenbasis the norm z of the displacement obeys $`z_{\rm next}\le e^{\ell_a}z+Cz^2`$ in both directions. Iterating gives $`z_j\le2e^{j\ell_a}z_0`$ while $`e^{j\ell_a}z_0\le c`$ for sufficiently small c: divide by $`e^{j\ell_a}`$ and sum the resulting geometric bound on the quadratic terms. Use disjoint neighborhoods of all lifts of all minima, and count the two stays per crossing in one period, extending across the end as necessary. Monotonicity and the translation by $`2\epsilon`$ ensure that different lifts give disjoint visits and that no crossing is counted twice, except for a bounded endpoint cost. Therefore

```math
                   N\ge T_*\log(1/\Delta_N)-O(1),
```

which gives the lower bound of (19).

**Upper bound.** Between each two consecutive minimizing sites in the direction of travel, center the minimizing paths of (18) at a crossing of the midpoint. By (20) successive centers separate by a number of steps tending to infinity, using the exit estimate with sufficiently small neighborhoods. Along a common subsequence we get a doubly infinite monotone path in the closed interval between each pair, by compactness on finite windows. The total J cost of all these paths in one period is at most $`E_\infty`$ by (10), continuity of J and disjoint windows. Each path converges to the two designated endpoints: monotonicity gives limits, finite J cost forces them to be zeros of $`F-e`$, and they straddle the midpoint. No path reaches a limiting endpoint in finite time, since two successive equal sites there force the constant continuation. On the tails the three-site recurrence holds by passage to the limit in its smooth neighborhood.

On a tail approaching a, number the sites toward a, and let $`t_i`$ be their distances from a. Then $`t_i=O(e^{-\ell_a i})`$. Here are details to retain the precise exponent. From (17) and the smooth recurrence,

```math
  t_{i-1}+t_{i+1}-2\cosh(\ell_a)t_i
                         =O(t_{i-1}^2+t_i^2+t_{i+1}^2).
```

First absorb small linear multiples on the two sides to get
$`t_{i-1}+t_{i+1}\ge2\cosh(u)t_i`$ for fixed $`\ell_a/2<u<\ell_a`$ sufficiently far out. Comparison with a decaying exponential of rate u gives $`t_i=O(e^{-ui})`$. Now the displayed left side is bounded below by $`-C e^{-2ui}`$; an upper comparator is
$`C' e^{-\ell_a i}-C'' e^{-2ui}`$, first choosing $`C''`$ large enough for the difference inequality and then $`C'`$ for the initial value. Both comparisons use the maximum principle on the half-line, since the compared functions tend to zero.

Truncate the two tails incident to each a at distance in steps
$`\lfloor N/(2\ell_a T_*)\rfloor-O(1)`$ from their respective midpoints. Join the cut ends through a. The extra cost there is $`O(e^{-N/T_*})`$, because J is smooth near the diagonal minimum, nonnegative and zero at $`(a,a)`$. Indeed g in that neighborhood comes from the smooth branch. A fixed subtraction in each length makes room for the joining steps; unused steps may be spent at any minimum for free. This produces N steps and exactly one turn, with total cost at most $`E_\infty+O(e^{-N/T_*})`$. This proves (19).

### 7. From action to speed

At $`h_N=2/(Nq)`$ the first difference in (6) equals $`\Delta_N/(Nq)`$. By (19) this gives the first estimate of (6) at those arguments, and (7). For general h the difference is nondecreasing with h on the specified side of a supporting line. Interpolating between consecutive $`h_N`$ changes the comparison by at most a constant factor. For v zero, the minimum of W is unique modulo two and $`W''=4Cc`$ there, giving the stated value of $`A_0`$ by (17).

Write $`f(h)`$ for this convex difference. Every subgradient at h is comparable to

```math
                          h^{-1}e^{-A_v/h}.                        \tag{21}
```

For the upper bound take a secant to $`h+h^2`$; for the lower take a secant from $`h-Lh^2`$ where fixed L is so large that $`f(h-Lh^2)\le f(h)/2`$, possible by (6). With $`x=\epsilon(R(\theta_0+\epsilon h)-v)>0`$, the subgradient of f at x contains $`2Kh`$, since $`\beta'_\epsilon(v)=2K\theta_0`$. Hence

```math
          h\asymp x^{-1}e^{-A_v/x},\qquad
          \log(1/h)=A_v/x-\log(A_v/x)+O(1).
```

First $`A_v/x\sim\log(1/h)`$; substituting once more proves the second part of (6). Together with (15) it proves the assertions on the modulus.

To pass to the adjusted profile, use (15). The derivative in $`\theta`$ in the second minimization of (1) is

```math
             2P\{(1-\zeta)\theta+\zeta R(\theta)-\omega\}.
```

Thus the transformation

```math
              \omega=(1-\zeta)\theta+\zeta R(\theta)               \tag{22}
```

is a strictly increasing homeomorphism whose inverse gives the unique minimizer. The inverse is $`1/(1-\zeta)`$-Lipschitz and the adjusted speed is $`1/\zeta`$-Lipschitz. The transformation commutes with translation by two. It scales the lengths of all locks by $`1-\zeta`$, so their union in a full period has length at most $`2(1-\zeta)`$. In particular the complement of their interiors, although nowhere dense, has positive length after adjustment. Also

```math
                        {\cal M}'(\omega)=2P(\omega-\theta(\omega)).
```

On each lock this gives the first line of (8).

At the outside neighbor $`\omega_0+\epsilon h`$ put
$`d=\epsilon(\theta(\omega_0+\epsilon h)-\theta_0)`$ and
$`x=\epsilon(R(\theta_0+\epsilon d)-v)`$. Then

```math
              h=(1-\zeta)d+\zeta x,\qquad d\asymp x^{-1}e^{-A_v/x}.
```

As $`d=o(h^2)`$, we obtain $`d\asymp h^{-1}e^{-\zeta A_v/h}`$, with **constant-factor** precision in this estimate. The derivative in h of the second difference in (8) is $`2P d`$. Integrating the last comparison proves (8), by the substitution $`s=\zeta A_v/h`$, and gives one-sided second derivatives $`-2K/(1-\zeta)`$ and $`2P`$. This completes Theorem 3. $`\square`$

### 8. What passes back to the grids

In [G] the small spacing parameter is $`\rho=|r|>0`$, with sign $`\epsilon=\operatorname{sgn}r`$, and $`\omega=1/(2\rho)-1`$ modulo two. The two bounded coordinates at an optimal adjustment are $`A=D_*/\rho^2,\ H=\eta/\rho^2`$. Let $`(A_1,H_1)`$ be the unique pair minimizing $`{\cal P}`$ subject to $`b=1`$. Then for **every** true optimum in the fixed small box of [G, Theorem 2],

```math
        (A,H)=\epsilon\{\omega-\theta(\omega)\}(A_1,H_1)
                                          +O(\rho^{1/4}).          \tag{23}
```

Indeed the objective after normalization by $`4\rho^4`$ differs by $`O(\rho^{1/2})`$ from
$`{\cal P}(A,H)-\Lambda(\omega-\epsilon b(A,H))`$ on bounded sets by [G, Theorem 1]. All true optima are bounded in these coordinates by [G, Theorem 2], and bounded trials are available. The limiting objective splits into the scalar function in (1) and the positive quadratic form on the kernel of b at the residual vector $`(A,H)-b(A,H)(A_1,H_1)`$. The scalar derivative has lower slope $`2(P-K)>0`$ by (22). Thus value error bounds the squared distance from the unique optimal pair, giving (23).

For example on any one limiting lock with speed v this pair, apart from the sign, is simply
$`\zeta(v-\omega)(A_1,H_1)/(1-\zeta)`$. The exponentially small discrepancy outside a locked parabola in (8) is visible in the normalized **value** estimate of [G] whenever
$`h e^{-\zeta A_v/h}\gg \rho^{1/2}`$ with ratio tending to infinity, for instance $`h=c'/\log(1/\rho)`$ with $`c'>2\zeta A_v`$ along phases approaching that endpoint at this rate. This comparison concerns the stationary grid limit. It gives no error estimate on the original coding problem at a fixed blocklength.
