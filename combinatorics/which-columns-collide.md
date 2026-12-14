# Which columns collide?

## A point process inverse and a strict hierarchy in the number of hidden rows

*内部候选证明。依赖[生日碰撞的补全律][B]与[单计数的逆向构造][I]。未经外部同行评议或机器形式化。*

只看生日碰撞总数时，允许少查固定的几行，和只少查一行，极限中没有区别。但如果还问**撞的是哪两列**，少查的每一行都可以带来严格的变化。其实只要把列分成前后两半，分别看三种配对，就能区分相邻的两级。

这里把碰撞记在一张三角形图上，同时记下差一个比特、两个比特等等的近碰撞，只考察经过独立随机排列的任意固定轴。删一行时，我们给出整张图及其近碰撞图的充要条件。删 $`r`$ 行时，我们刻画所有可能的随机强度，并区分给定强度时可取的泊松例与尚未刻画的原点联合律。关键约束不是半正定性，而是把一个有界的 $`r-1`$ 次多项式族放进同一个符号空间。

## 1. Pair locations

Let $`N=2^n,\ \binom b2/N\to\lambda\in(0,\infty)`$. For fixed $`r\ge1`$, require that **every** $`n-r`$ rows of a random binary table with n rows and b columns give the uniform law on the entire subtable. Put $`Y_i\in\mathbb F_2^n`$ for its columns. On

```math
\Delta=\{(x,y):0\le x\le y\le1\},\qquad
       \Lambda(dx\,dy)=2\lambda\,dx\,dy\big|_{\Delta},
```

record the finite point measures

```math
X_{v,n}=\sum_{i<j:\,Y_i+Y_j=v}\delta_{(i/b,j/b)}
                 \qquad(v\in G=\bigoplus_{i\ge1}\mathbb F_2).       \tag{1}
```

For these marks order the rows by an independent uniform permutation, padding by zeros. In particular $`X_{0,n}`$ does not use that permutation. Use weak convergence of finite measures, jointly on all finite lists of marks. We write $`\Pi_\nu`$ for a Poisson point process with finite mean measure $`\nu`$, and $`\sigma_v=(-1)^{|v|}`$.

First take $`r=1`$ and also record

```math
h_n=\frac1b\sum_i \sigma_{Y_i}\delta_{i/b}.
```

Its limits are signed measures $`h(x)\,dx,\ |h|\le1`$. In all such statements the bound on a density holds almost everywhere.

**Theorem 1 (one hidden row).** The exact list of joint limiting laws is as follows.

* Choose a random h as above and a random finite point measure $`X_0`$. The **only** condition on their joint law is

```math
X_0+\Pi_{(1-h(x)h(y))\Lambda}
                      \ \stackrel{\rm law}=\ \Pi_{2\Lambda}.         \tag{2}
```

On the left draw the Poisson process after observing $`(h,X_0)`$, with the stated conditional law.
* Given $`(h,X_0)`$, all the other $`X_v,\ v\ne0`$, are conditionally independent with respective laws

```math
\Pi_{(1+\sigma_v h(x)h(y))\Lambda}.       \tag{3}
```

The result includes the sign of h. Simultaneous reversal of the sign need not be a symmetry of the law. The original collision process need not be Poisson given h. Nor does (2) assert that the added noise is independent of $`X_0`$.

To state the general result, use dyadic intervals A of positive length in $`[0,1]`$, with an endpoint convention giving partitions. Let $`b_A=\#\{i:i/b\in A\}`$ and use

```math
\begin{split}
 u_{A,n}(w)&=b_A^{-1}\sum_{i:i/b\in A}(-1)^{w\cdot Y_i},\\
 K_n(A,C)&=\sum_{|w|>n-r}u_{A,n}(w)u_{C,n}(w).
 \end{split}                                                        \tag{4}
```

Use zero for an empty A. We take coordinatewise limits for this countable family, jointly with (1). Let $`\Omega`$ carry countably many independent fair signs, with product law P. Degree at most d here means that the Walsh series in the signs, in second norm, has no terms above level d.

**Theorem 2 (all fixed r).** The observables (1),(4) are jointly tight.
**(i)** In every limit there is a random function $`f:[0,1]\times\Omega\to[-1,1]`$ of degree at most $`r-1`$ in the signs, with

```math
\begin{split}
 K(x,y)&=\int f(x,\omega)f(y,\omega)\,dP(\omega),\\
 K(A,C)&=\frac1{|A||C|}\int_{A\times C} K(x,y)\,dx\,dy .
 \end{split}                                                        \tag{5}
```

One may enlarge the probability space for this representation. K is determined almost everywhere by the observables. Random functions are understood as random elements of the corresponding separable $`L^2`$ spaces.
**(ii)** We have

```math
X_0+\Pi_{(1-K)\Lambda}
                   \ \stackrel{\rm law}=\ \Pi_{2\Lambda}.           \tag{6}
```

Given $`(K,X_0)`$, the other processes are independent with laws $`\Pi_{(1+\sigma_v K)\Lambda}`$. At $`r=1`$ one can additionally condition on h in this last assertion and use h for f.
**(iii)** Conversely, **every law of f** as in part (i) realizes its K, with all $`X_v`$, even at $`v=0`$, conditionally independent Poisson processes given K, of means $`(1+\sigma_v K)\Lambda`$.

For $`r>1`$ this last assertion does not prescribe an arbitrary dependent origin process satisfying (6). Theorem 1 does, for $`r=1`$. A different consequence is the scalar result for the **whole field**: if we keep only total counts and $`K([0,1],[0,1])`$, the exact list for every r is given by [I, Theorem 1] at zero, with the other counts independently Poisson given the zero count and the parameter, of means $`\lambda(1+\sigma_v K([0,1],[0,1]))`$. Indeed part (ii) gives the conditional statement since those means use only this scalar. Sufficiency follows by the one-row realizations in [I], passing to subsequences and using uniqueness of the resulting total-count law.

**Corollary 3.** For each $`r\ge2`$, even the possible laws of the three counts of collisions within or between two halves of the columns strictly increase from $`r-1`$ to r. No nonzero difference marks or spectral observations are needed for this comparison.

We shall prove the last statement in §5. The proof of Theorem 2 uses a vector version of the limiting argument of [B]. The inverse in Theorem 1 uses a type version of the packing of [I]. Details matter in the latter, since the probability of keeping a projected pair can now vanish.

## 2. Counts with types and the distinguished site

Partition the columns into finitely many types by fixed intervals of lengths $`d_i>0`$; use dyadic partitions for the passage to the limit. A pair type is $`e=ij,\ i\le j`$, ignoring order. Write

```math
\lambda_e=(2-{\bf1}_{i=j})d_i d_j\lambda .
```

Let $`X_v^e`$ denote the limiting counts of this type at site v. Projection away from any r axes gives, in the limit, independent Poisson counts of means $`2^r\lambda_e`$ for distinct pairs (projected site, type). Indeed the factorial moment proof of [B, §2] applies with these label restrictions. Disjoint pairs give the indicated rates and overlapping graphs can be bounded by dropping types, so contribute $`o(1)`$. All moments of fixed order are bounded, also before projection by domination. Tightness of the point measures follows by bounding their total masses on the compact triangle. No limiting points lie on dyadic boundaries or on the diagonal almost surely: for each fixed mark the expected count in any region is bounded by $`2^r/N`$ times the number of candidate index pairs. Apply this to open strips and shrink their width. Thus all the indicated finite-partition counts are read from a joint limit.

The following extension of [B, (6)] holds in second norm, writing $`X_{v,n}^e`$ for the finite-table counts and $`A_i,A_j`$ for the intervals:

```math
\frac1n\sum_{l=1}^n X_{e_l,n}^e
           =\lambda_e(1-K_n(A_i,A_j))+o_{L^2}(1).                  \tag{7}
```

Here $`e_l`$ denotes a coordinate unit word. For a single type this is [B, (6)], applied to that subtable. In particular the positive excess of $`K_n(A_i,A_i)`$ above one tends to zero in second norm. For two different types apply the same assertion also to their union and subtract the two individual formulas. The exact expression for its coefficients in (4) is the weighted average of the individual coefficients with weights proportional to the sizes, and the squaring produces the cross term. All replacements of convergent deterministic weights are justified by the diagonal bounds and Cauchy–Schwarz. This proves (7) and tightness in (4). On a joint limit we therefore have

```math
m_e=\lim_{l\to\infty}\frac1l\sum_{a=1}^l X_{e_a}^e
                   =\lambda_e(1-K(A_i,A_j))                       \tag{8}
```

in second norm, by the sampling-without-replacement argument at the end of [B, §5].

We detail the use of the rooted field argument. All finite types can be handled **together** in [B, §§3–5]. For a generating function test $`F=\prod_{v,e} z_{v,e}^{X_v^e}`$ on distinct pairs of sites and types, $`0<z_{v,e}<1`$, let $`M_a F`$ be its second-norm empirical average over translates by $`a`$ fresh axes, as in [B, (9)]. The law is invariant under finite permutations of the axes, not necessarily translations. Then

```math
\begin{split}
 M_1 F
    &=\exp\left(\sum_{v,e}\lambda_e(1-\sigma_v K(A_i,A_j))(z_{v,e}-1)\right),\\
 E[F\,M_1 F]&=\exp\left(\sum_{v,e}2\lambda_e(z_{v,e}-1)\right).
 \end{split}                                                        \tag{9}
```

Here $`e=ij`$, so the $`M_1`$-means are $`m_e`$ at even sites and $`2\lambda_e-m_e`$ at odd sites. To check the extension, allow each factor of the monomial in [B, (11)] its own type. Products of sums with a fixed set of r face axes are independent over distinct fresh shifts as there. In mixed terms splitting at an axis does not change any type. The induction on total degree with the difference equation [B, (12)] and the invariant-field martingale [B, (13)] is unchanged. In the descent by face dimension use distinct pairs (face, type) instead of distinct faces. Merging parallel faces along a fresh axis preserves this distinctness. The two empirical generating functions multiply to the product Poisson generating function as in [B, (14)], now with means $`2^{t+1}\lambda_e`$ when descending to dimension t. The decomposition into independent Poisson coordinates there is a vector result and applies also across types. The means in dimension zero follow from (8) and the complementary means; at positive dimensions the parities balance. This proves (9), including its second identity by [B, (15)].

Here is a useful further implication. Let D be **any** auxiliary data jointly invariant with the field under finite axis permutations, with the permutations acting trivially on D. Fix an axis i. For a test F using sites not involving i and a bounded test Z of D and of finitely many sites not involving i, invariance gives

```math
E[F(T_i X)Z]=E[(M_1 F) Z].                    \tag{10}
```

Indeed average the left side with i replaced by any other fresh axis outside the fixed supports. Thus, if D includes the $`m_e`$, the sites involving i have their product Poisson law **conditionally** on D and the entire field of sites not involving i. Their means are $`2\lambda_e-m_e`$ at even sites and $`m_e`$ at odd sites: the shift reverses parity. For any finite list, remove the sites involving one axis, then those involving another, until only the zero site remains. Applying (10) at each step proves the claimed conditional independence off zero. The invariant auxiliary data can in particular include all of (4) in the limit and, at $`r=1`$, the signed measure with density h. For the latter the bound on the density follows directly from domination of its variation by the uniform grid measure.

The identity at zero in (9) gives (6) on every dyadic partition by (8). The conditional laws off zero similarly give the required intensities on every partition. After (5) is established this proves the point process statements: the pair-type partitions refine to points and generate the Borel sets, and the boundary sets in question have zero intensity. At $`r=1`$, (4) is just the product of the corresponding averages of h in the limit, so these conclusions already give the necessity in Theorem 1.

## 3. Why the hidden spectrum is a bounded polynomial

We give the compactness argument; bounded second norms alone would incorrectly allow energy to escape to fresh coordinates. Let $`d=r-1`$. Use the signs $`\omega_j=(-1)^{y_j}`$ of a word y, and $`\chi_S=\prod_{j\in S}\omega_j`$. For an interval A define the degree d (or lower) polynomial

```math
f_{A,n}=\sum_{|S|\le d} \alpha_{A,n}(S)\chi_S,\qquad
    \alpha_{A,n}(S)=\frac1{b_A}\sum_{i:i/b\in A}
                                      \sigma_{Y_i}\chi_S(Y_i).
```

The Gram entries are exactly (4). For every fixed A and positive integer q,

```math
\|f_{A,n}\|_{2q}\le1+o_{\mathbb P}(1)               \tag{11}
```

where the norm uses fresh uniform signs, not the table.

Indeed, every empirical character at nonzero visible frequency has mean zero and variance $`1/b_A`$. With probability tending to one all of them in any prescribed range of **bounded** weights or bounded complementary weights are exponentially small, by a union bound over polynomially many. For this argument take both bounds at least $`1+2qd`$. Write g for $`f_{A,n}`$ and E' for the empirical average in A. Powers through $`2q`$ have polynomially bounded Fourier one-norms since each coefficient of g is bounded by one. Orthogonality and the preceding estimates give, on the good event,

```math
E g^{2q}= E'\sigma\,g^{2q-1}+o(1),\qquad
 E'g^{2q}=E g^{2q}+o(1),
```

where E uses uniform signs. In the first identity all terms above degree d in $`g^{2q-1}`$ have visible complementary characters. Apply Hölder to the empirical average to obtain (11).

**A compactness lemma.** Suppose the polynomials $`g_n`$ have degree at most d, and $`\limsup_n\|g_n\|_{2q}\le1`$ for every fixed q. Set $`I_i(g)=\sum_{S\ni i}\widehat g(S)^2`$. If $`B_n`$ are sets of coordinates with $`\max_{i\in B_n} I_i(g_n)\to0`$, then

```math
\sum_{S:\, S\cap B_n\ne\varnothing}
                                    \widehat g_n(S)^2\to0 .         \tag{12}
```

To prove this, assume on a subsequence that at least $`\epsilon>0`$ energy meets $`B_n`$. There is a subset C of $`B_n`$ such that at least $`2^{-d}\epsilon`$ energy meets C exactly once: use independent fair retention. Keep just the terms meeting C exactly once, to obtain

```math
h=\sum_{i\in C}\omega_i a_i(\omega_{C^c}).
```

In every $`L^{2q}`$, $`\|h\|_{2q}\le C_d\|g_n\|_{2q}`$ with the constant independent of q. To see this, independently refresh each sign in C with probability $`1-t`$. The averaging operator multiplies the terms meeting C k times by $`t^k`$. Interpolate at $`d+1`$ fixed points of $`[0,1]`$ to extract its linear coefficient. If $`d=0`$ the assertion is immediate.

Each $`\|a_i\|_2^2\le I_i(g_n)`$, and their sum is bounded. Thus $`E\sum_i a_i^4=o(1)`$, using the elementary inequality $`\|a\|_4\le3^{d/2}\|a\|_2`$ at degree at most d. For a proof on finitely many signs, split $`a=u+\omega v`$, giving $`E a^4=E(u^4+6u^2 v^2+v^4)`$. Induct on the number of signs using Cauchy–Schwarz and the bounds with degrees d and $`d-1`$ on u and v; their second norms squared add. Start with constants.

Write $`Z=\sum_i a_i^2`$, so $`E Z\ge2^{-d}\epsilon,\ E Z^2=O_d(1)`$ by the same fourth-moment bound. With probability at least $`c_{d,\epsilon}>0`$ we have $`Z\ge2^{-d-1}\epsilon`$ and $`\sum_i a_i^4=o(1)`$, by Cauchy–Schwarz and Markov, taking a sufficiently slow threshold tending to zero. On this event, conditional on the outside signs, just the terms with q distinct indices used twice each in $`h^{2q}`$ give at least

```math
(2q-1)!!\,Z^q(1-o(1)).
```

Indeed the omitted repetition probability for q draws proportional to $`a_i^2`$ is at most $`\binom q2\sum_i a_i^4/Z^2`$. The other surviving terms also have nonnegative expectations. Taking q sufficiently large but fixed contradicts the uniform $`C_d`$ bound as $`n\to\infty`$. This proves (12).

Enumerate the dyadic intervals as $`A_s,\ s\ge1`$. Reorder the signs of the polynomials in decreasing order of

```math
\sum_{s\ge1} 2^{-s}
              I_i(f_{A_s,n})/(1+\|f_{A_s,n}\|_2^2),
```

breaking ties arbitrarily; this order is **not** used in (1). The sum over i is at most d. For each fixed s, (11) and (12) imply tightness of the reordered coefficients in $`\ell^2`$ on finite subsets of the positive integers. Here is the tail argument explicitly. If the tail energy on terms meeting coordinates past j did not tend to zero in probability in the iterated limits n then j, choose a subsequence with $`n,j\to\infty`$ and such energy bounded below with probability bounded away from zero. We can select deterministic outcomes with this property and with the norm bounds $`1+o(1)`$ for every fixed q by (11) and diagonalization. On those outcomes each influence past j is $`O_s((1+d)/j)`$, contradicting (12). Finite-coordinate tightness and the tail bound give tightness in the Hilbert space: one can impose successively smaller tail bounds at increasing cutoffs with summable exceptional probabilities, enlarging cutoffs for any finitely many earlier n.

Pass jointly to a limit of these countably many polynomials in second norm. Each limiting $`f_A`$ has degree at most d and is bounded by one, since its $`2q`$-norm is lower semicontinuous and (11) holds for every q. Their inner products are the limiting K entries. A parent interval gives the average of its children's polynomials: the finite identity has weights tending to $`1/2`$, and the ordering of coordinates was common. Thus the functions constant on each dyadic cell A with value $`f_A`$ form a bounded second-norm martingale on the interval times $`\Omega`$. Its limit f is bounded by one, has the indicated degree and averages to each $`f_A`$. This argument is pathwise on the limiting data, and the limit is measurable by second-norm convergence. It gives (5). Dyadic averaging in two coordinates also recovers K in second norm. This finishes parts (i) and (ii) of Theorem 2.

## 4. Realizing the intensity

Suppose first that f is a deterministic step function in the label variable with dyadic steps, depending on only finitely many signs. Draw columns independently, with column i giving word y probability

```math
2^{-n}\left(1+\sigma_y f(i/b,\omega(y))\right).         \tag{13}
```

All nonconstant characters in this expression use at least $`n-r+1`$ axes, so every required subtable is exactly uniform. The coefficients in (4) concentrate about their means jointly in squared norm: on each fixed label interval the total expected squared error is at most $`O_r(n^{r-1})/b_A`$. Their means are given by averaging the Fourier coefficients of f over the column grid in A. Thus the limits are those in (5).

For a fixed list of marks the permuted supports avoid the finitely many special signs with probability tending to one. For such v the probability that columns i and j differ by v is

```math
N^{-1}(1+\sigma_v K(i/b,j/b)),
```

by multiplying (13) and its translate and summing; in particular this holds at zero. The disjoint-pair factorial moments now give independent Poisson point processes of the indicated intensities. In the overlapping graphs the earlier bound still holds up to constants since the column atoms are at most $`2/N`$. This proves the assertion first on partitions refining the steps, which suffice for the process limit.

The same construction conditional on a random f with these fixed cutoffs works by bounded convergence. For general f take conditional averages over increasingly fine dyadic intervals and the first increasingly many signs. These preserve the bounds and degree and converge in second norm almost surely. The kernels converge in first norm by Cauchy–Schwarz, so all the indicated finite lists of conditional Poisson laws converge as well, for instance by coupling through the common part of the intensities. A diagonal choice of cutoffs proves part (iii).

## 5. Separating two successive levels by a lattice obstruction

Divide the labels into two halves A and C. Let $`d=r-1\ge1`$. In (13), use on A the sign which is negative if and only if the first d signs are all positive, and on C its copy on the next d signs. These two degree d functions are independent under P, of mean $`1-2^{1-d}`$ each. The within-half counts have means $`2\lambda_{AA},2\lambda_{CC}`$, and the cross count has law

```math
{\rm Poi}\big(2\lambda_{AC}(1-p_*)\big),\qquad
                    p_*=\frac{2^d-1}{2^{2d-1}}.                     \tag{14}
```

Suppose even these **three marginal laws** held one level lower. The mean identity from (6) forces $`K(A,A)=K(C,C)=1`$ almost surely. The two functions in (5) averaged on the two halves must therefore each be sign-valued, of degree at most $`d-1`$. Write their random conditional disagreement probability under P as p. Then

```math
p\in 2^{-2(d-1)}\mathbb Z .            \tag{15}
```

Indeed each sign-valued polynomial of bounded degree on countably many signs uses only finitely many coordinates. For degree $`l\ge1`$, each nonzero first difference divided by two takes the values $`0,\pm1`$ and has support probability at least $`2^{-(l-1)}`$. To see the support bound for a nonzero polynomial take a highest-degree monomial: on almost every fixing of the other signs its coefficient is the same nonzero constant. This follows by orthogonality, since higher terms are absent. At least one assignment on those finitely many signs must therefore survive. The sum of the first-difference squared norms is at most l, proving finiteness. Constants need no argument. Now the disagreement indicator is the square of half the difference of the two polynomials. It is integer-valued of degree at most $`2(d-1)`$; expanding in zero-one variables gives integer multilinear coefficients by finite differences. Its expectation satisfies (15).

This discreteness matters even though p can be random and depend on the cross count X. By (6) the conditional extra Poisson mean is $`2\lambda_{AC}p`$. Evaluate the completion generating function at

```math
z=1+\frac{2\pi\mathrm i}{2\lambda_{AC}2^{-2(d-1)}} .
```

All evaluations are legitimate because the completed count is Poisson and dominates X. The noise contributes exactly one for **every** p by (15), and the right side is one as well. Thus $`E z^X=1`$. But (14) gives $`-1`$, since $`2^{2(d-1)}p_*`$ is an odd half-integer. This contradiction proves Corollary 3: the lower class is included by projection and the displayed example separates it strictly.

## 6. A type version of the packing lemma

We now prepare the sufficiency in Theorem 1. Fix finitely many label types as in §2. A vector a of biases has $`0<a_i<1`$ and

```math
p_e(a)=a_i a_j+(1-a_i)(1-a_j),\qquad e=ij.
```

Write $`U_a`$ for the law of independent columns giving each even word mass $`2a_i/N`$ and each odd word $`2(1-a_i)/N`$ for type i. Let X be the vector of counts at zero, and $`{\rm Bin}(\boldsymbol j,p)`$ a vector of independent binomial variables with the indicated coordinate parameters.

**Lemma 4.** Suppose we have finitely many such vectors $`a^l`$ and nonnegative, finitely supported functions $`g_l`$ on count vectors with

```math
\sum_l E g_l({\rm Bin}(\boldsymbol j,p(a^l)))\le1
                                   \quad\text{for every }\boldsymbol j.  \tag{16}
```

There are admissible one-row laws dominating

```math
(1-o(1))\sum_l {\bf1}_{G_{l,n}}\,g_l(X)\,U_{a^l},
                        \qquad U_{a^l}(G_{l,n})\to1 .
```

We prove the lemma by the method of [I, Proposition 2], spelling out the changes to the tests, the identification of clusters, and the inversion. Fair coloring is still the reference measure; what we need is a **single common all-even branch** for all bias vectors.

Take any dual witness A of [I, §2]: a nonnegative function of mean one under the fully uniform table, written as a sum of real functions each omitting one row. Let W have density A under the independent all-even law, and Y have density A under $`U_a`$ for a fixed vector a. These are probability laws. Color each word in Y by its parity, red for even. The observation of the colors and the two within-color arrays of differences, with all labels retained, agrees in law with that on W given **independent** red probabilities $`a_i`$ by type. This is [I, (5)]: on each omitted-row summand the change to a specified color vector still translates all blue columns by the same unit word, and its weight is precisely the product of the type-dependent probabilities.

For each a and finitely supported nonnegative g, we claim

```math
E_Y[{\bf1}_G g(X)]\le
 E_W\left[{\bf1}_{\text{no three equal}}\,
                   E g({\rm Bin}(X(W),p(a)))\right]+o(1),           \tag{17}
```

uniformly over witnesses. G is the good set of [I, (14)] with the adjustments below. Once this holds, sum over l with exactly the same W on the right. The result and (16) give the lemma by finite-dimensional separation as in [I, §2].

**The cutoff and the two tests.** Use [I, §§3–5] with the same scales $`n^{1/5}, n^{7/10}, n^{4/5}`$ and the same contrast functions, additionally allowing prescribed label types at every slot. In the section vectors set a term equal to zero when its labels have wrong types, with the same convention at external slots; include all these variants. For the small-section estimate [I, (8)], after conditioning on the color vector each random slot is uniform on its parity class. The deterministic zero factors can only discard eligible label choices in each slot. More explicitly the moment proof first divides the labels randomly among the free slots, and one then intersects each assigned list with its designated type. The integrated factors in [I, (9)–(10)] and the reverse-order count of reused labels use only the upper bound b on the list sizes. The finitely many additional restrictions at fixed arity therefore preserve the estimate.

In forming the cutoff $`\Gamma`$, use this enlarged list. A deleted or restored slot carries its fixed type. The section estimates and the mixed-difference bounds [I, (12)–(13)] apply without a change in the powers: a forced label is a higher section with a prescribed type. When that section is taken on the full table, one must exclude reuse of the forced labels by free slots, which amounts to finite inclusion-exclusion forcing further slots. In particular the far sums with a table-dependent deletion cutoff are still $`o(1)`$ by the last argument in [I, §4]. The matching cutoffs and goodness assertions in [I, (14)] use only the bound $`2/N`$ on each independent atom. The cutoffs $`\gamma,R`$ there are observable in the common observation, since translations within each color do not change the indexing of the types.

Use the two tests [I, (15),(16)] with any prescribed ordered list of types in the tuple. The probability in each denominator is now the probability of that label's color for its **own** type. All are bounded away from zero for fixed a. Dividing out the tilt on the tuple gives precisely the same cancellation in the omitted row. For the first test we retain a function of the anchor color. For the second, with an all-equal tuple and a sign, we retain neither the anchor nor the isolation test. The outside tests may include types of all non-isolated vertices. In the first test the exceptional-label argument of [I, §5] uses the same bounded number of deletions and the same two matching numbers, irrespective of types. Thus after fixing the exceptional labels used one is summing the far kernels with allowed slot restrictions, proving the required truncation.

**The local law.** Couple W and Y through the common observation, pass to subsequences on the finite strata of R, weight by $`\gamma`$, and keep finite total equal-pair counts, just as in [I, §6]. This means retaining the sum over finite limiting R, not conditioning on a value or exposing it as part of the subsequent test. The lower bound on any red probability is positive, so a diverging matching on W still gives a diverging red matching in probability, and finiteness agrees on the two sides. Record types in addition to the bounded-distance cluster records and keep the exterior counts by pair type. A cluster is a class of at least three labels at finite mutual distances in the subsequential records. The finite-record argument uses at most a bounded number of labels on each fixed R stratum for any bounded-diameter triple and its component. Excluding the finitely many labels of clusters and exterior equal pairs from the cutoff leaves W with independent colors on them in the weighted limit, by the bounded-change argument there. Their probabilities are those of their own types, since the selection on W did not inspect the colors.

On Y, given cluster sizes and label types, there are latent equality partitions, with the actual equality partitions obtained by independent coloring by type and splitting each block by color. This description holds jointly with the two vectors of exterior monochromatic equal-pair counts, before assigning colors inside the clusters. To verify it, fix the other data as in [I, Lemma 4]. Order a chosen cluster uniformly, testing its ordered types. Divide each color-pattern mass by the product of the corresponding type probabilities. For a partition with at least two blocks the first test above gives the same identity with any centered row function in [I, (7)]. Indeed take the limit first at fixed R cutoff and outside distance cutoff, then increase the distance cutoff to isolate the full cluster, and finally increase the R cutoff. The bounded number of possible choices at the last step follows by fixing the list of other clusters. Extra types only restrict this count. Analytic continuation to row functions of modulus at most one, then testing each product of block signs relative to a suitable anchor, gives equal masses for all compatible imposed block colors as in [I, (17)]. For a single block, the second test may select a proper subset of a larger cluster. Impose the equality partition on its remaining labels by inclusion-exclusion among those remaining labels only. There are then at least two blocks; the contributions cancel since the selected labels' color weights were divided out and the other weights do not change. This proves the same assertion for one block. The all-red partition measure now gives the latent law by inclusion-exclusion. This argument permits correlations of the latent data with the exterior counts.

**Inverting single-color observations.** A type of cluster now includes its label types and an equality partition. Forget orderings up to type-preserving permutations. Use the signed difference $`\zeta(\mathcal C,r_+,r_-)`$ of the two weighted laws as in [I, §7]: on Y use the latent cluster multiset $`\mathcal C`$ with exterior pair counts by color and pair type; on W use its uncolored clusters and its colored exterior pairs. The two restrictions to monochromatic clusters of size at least three and monochromatic equal pairs are observed jointly. In particular within-cluster restrictions of size two contribute to the observed exterior counts if equal.

Use one variable $`0<z_e<1`$ per red exterior type and one $`0<w_e\le1`$ per blue type. On blue clusters actually observed, take a deterministic maximum matching of identical words and use its blue pair types for the monomial in w. One can choose the lexicographically first vector of type counts among the maxima; no order of the labels is required. On restrictions of size two use this same rule. Let $`T_\pi(\phi,z,w)`$ denote the expected factor for independently coloring one latent cluster of type $`\pi`$: a red restriction of size at least three receives $`\phi`$ at its restricted type, a red size-two equality receives $`z_e`$, other small red restrictions receive one; multiply by the blue monomial just specified. With standard multi-index notation,

```math
\sum\zeta z^{r_+}w^{r_-}
                       \prod_{\pi\in\mathcal C}T_\pi(\phi,z,w)=0.   \tag{18}
```

This uses no assumption about independence of the **exterior** counts on Y.

The bound [I, (20)] continues to hold in the form

```math
\sum |\zeta|\,\eta^{|\mathcal C|} z^{r_+}
                       e^{\delta |r_-|}<\infty                    \tag{19}
```

for each $`0<\eta<1`$ and fixed z, with some $`\delta>0`$; $`|\mathcal C|`$ counts labels. Indeed use red matching probability at least $`(\min_i a_i)^2`$ on each disjoint pair, and take the common scalar $`\tilde z`$ there at least $`\max(\eta,\max_e z_e)`$. The blue total counts matching size on both sides.

At $`w={\bf1}`$, the product transform in (18) is injective on signed functions of the multiset summable with each weight $`\eta^{|\mathcal C|},\ 0<\eta<1`$, using the tests $`0\le\phi\le1/2`$ decaying exponentially in cluster size. For clarity, take a finitely supported test $`\psi`$ between zero and $`1/4`$ and put

```math
t_i=a_i+s(1-a_i),\qquad
                 z'_{ij}=1-\frac{a_i a_j}{t_i t_j}(1-z_{ij}).
```

For small negative s thin each red label of type i independently with retention $`t_i/a_i`$. Use $`\psi`$ on large retained restrictions and $`z'`$ on retained size-two equalities. The expected test of a red restriction of size two is exactly its previous factor, and on larger restrictions this gives an allowed $`\phi`$ by the same binomial tail bound as in [I], using the minimum retention. Thus the transform vanishes for coloring probabilities $`t_i`$ and tests $`\psi,z'`$. It is analytic along $`0\le s\le1`$. Indeed locally at these real points, $`\max_i|1-t_i|<1`$, so the absolute factors for large sizes decay exponentially, since only boundedly many retained labels can contribute. For each bounded size at least three the real factor is strictly below one, since retaining all those labels has positive probability. Apply normal convergence as in [I, (21)]. At $`s=1`$ all labels are retained, hence the power series in the finitely supported variables $`\psi`$ recovers every coefficient.

Consequently (18) first gives vanishing at $`w={\bf1}`$ for each multiset separately, summing the marks with weight $`z^{r_+}`$. By (19) the transform is analytic in w near that point for each of the allowed tests: each cluster factor at one is exponentially small in its size, and moving w costs at most $`\max(1,\max_e|w_e|)`$ to the power of the size. Differentiate in all multi-indices by increasing total degree. Terms hitting a cluster factor vanish by the earlier orders, so the same injectivity gives vanishing of every derivative for each multiset separately. Thus the exterior series vanishes throughout the unit polydisk. At the empty multiset take $`w=z`$. Equality of these generating functions identifies the Y count vector there with the result of independently retaining W exterior pairs with probabilities $`p_e(a)`$ by type.

As in [I, §8], the good part on Y contributes at most this empty-list integral: on G the weight is one, R bounded and there is no triple of bounded diameter. The corresponding W integral is at most the right side of (17) in the limit, by nonnegativity and exhaustion by finite strata. The subsequence argument is uniform over witnesses, since it applies to every sequence of them. This proves (17) and the lemma. $`\square`$

## 7. From packing to an arbitrary signed bias

Suppose (2) holds. For a fixed dyadic partition let $`\bar h_i`$ be the mean of h on cell i and set $`a_i=(1+\bar h_i)/2`$. Write $`\mu_l(da)`$ for the joint law of the vector a and the event that the type-count vector of $`X_0`$ equals l. We use $`p_e=p_e(a)`$. In count coordinates, the conditional Poisson means in (2) are $`2\lambda_e(1-p_e)`$. The same-cell formula uses symmetry of the integral across the diagonal. Dividing the completed point probabilities by the product Poisson probabilities at $`\boldsymbol j`$ gives

```math
\sum_{l\le\boldsymbol j}\int
        \prod_e\left\{
         \frac{(j_e)_{l_e}}{(2\lambda_e)^{l_e}}\,
               e^{2\lambda_e p_e}(1-p_e)^{j_e-l_e}\right\}
               \mu_l(da)=1                                      \tag{20}
```

for every vector $`\boldsymbol j`$ of nonnegative integers, with falling factorials and $`0^0=1`$.

Unlike in [I], we cannot round all $`p_e`$ upwards freely, as they come from a common a. Also $`p_e=0`$ is allowed. On that event necessarily $`l_e=0`$ almost surely: for real $`z>1`$ the identity in that coordinate implies

```math
E\, z^{X_0^e} e^{-2\lambda_e p_e(z-1)}=1;
```

let z tend to infinity on the indicated event.

Discard an arbitrarily small mass by bounding all the counts l and then discarding the strata where any $`0<p_e<\epsilon`$, for $`\epsilon`$ sufficiently small. This can only decrease the left sides of (20). Now discretize the a vectors to finitely many nearby values with all coordinates **strictly** between zero and one. On strata $`p_e\ge\epsilon`$, the factor in braces is uniformly bounded and uniformly continuous in $`p_e`$ for the bounded $`l_e`$, **uniformly in** $`j_e\ge l_e`$: the tails are bounded by a polynomial times $`(1-\epsilon/2)^{j_e-l_e}`$. On $`p_e=0,\ l_e=0`$, a perturbation to $`p'_e`$ increases the factor by at most the multiplier $`\exp(2\lambda_e p'_e)`$ for every $`j_e`$. Thus all left sides after discretization are at most $`1+o(1)`$ as the mesh tends to zero, with the cutoffs fixed. Divide the discretized masses by such a common upper bound at least one.

At each resulting bias vector a divide the mass at l by the probability at l of independent Poisson variables of means $`2\lambda_e p_e(a)`$, all strictly positive. Take these ratios as the function g of Lemma 4. The resulting (20) inequalities are precisely (16), since dividing a binomial probability by that Poisson probability gives the factor in braces. Under each $`U_a`$ the type counts converge to those independent Poisson variables by §4 with step bias $`2a_i-1`$, and the signed measure $`h_n`$ has its indicated limiting cell masses by the ordinary second moment bound. Thus the part packed by the lemma tends to the prescribed discretized masses, up to the common scaling. The mass not controlled can be made arbitrarily small.

Finally refine the dyadic partitions while taking these errors to zero, by a diagonal selection over n. To make this precise, on each partition the laws of the finite count vectors and signed cell masses can be approximated arbitrarily closely in weak convergence, hence also their pushforwards to every coarser fixed partition by addition. Choose increasing cutoffs in n for the successively finer requirements. The resulting laws are tight by §2 and the variation bound on signed grid measures. Every limit then has the prescribed joint law of $`X_0`$ and h, since the dyadic counts and masses determine both and there are almost surely no corresponding boundary atoms. The other sites have their unique conditional laws by §2, so the **whole** claimed limit is realized. This proves Theorem 1. $`\square`$

The constructions are existence results for exact finite-table laws. They impose no symmetry on the order of the columns and no efficiency guarantee on sampling.

[B]: birthday-collisions-with-almost-all-rows-independent.md
[I]: which-birthday-laws-occur-with-one-hidden-row.md
