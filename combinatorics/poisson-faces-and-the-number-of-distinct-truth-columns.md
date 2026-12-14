# Poisson faces and the number of distinct truth columns
## A rigidity theorem on the infinite cube and a finite-support correction

*内部研究稿。未经外部评审或形式化，不作优先性主张。*

随机抽出一张有 $`n`$ 行的二进制表，要求任意 $`n-r`$ 行合起来完全均匀。把整列看作一个 $`n`$ 位字。当列数与所有可能的字数 $`2^n`$ 同阶时，有多少不同的字真的出现了？

如果只少查固定的 $`r\ge1`$ 行，典型答案有一个完整的区间。上端是通常的独立抽样，下端是只在偶校验字中独立抽样。更强的是，先随机选原点、随机排列方向，在任意固定大小的局部看每种字出现多少次，一切可能的极限都只能由一个参数混合而成。给定这个参数，所有位置独立，均值只分奇偶两档。

这不直接回答电路在支撑中最贵要付多少门。概率再小的投影也必须保留。我们另给一个改权步骤，删去过贵的表而**精确**保留全部规定的联合分布。在少查的行数趋于无穷但增长足够慢时，两条界碰到一起，给出最贵电路的首项。少查固定多行时，最贵与典型确实可以分离。

## 1. Statements

A table has $`n`$ rows, $`b`$ columns, and binary entries. Its law must give independent fair bits on the entire subtable in any $`k`$ distinct rows. The columns are words in $`G_n=\mathbb F_2^n`$. Write

```math
N=2^n,\quad r=n-k,\quad c_n=b/N,\quad
 X_v=\#\{\text{columns equal to }v\},\quad
 D=\#\{v:X_v>0\}.
```

In particular we count different **words**, not a choice of positions among the $`b`$ outputs. Laws may have arbitrary weights. Put

```math
a(c)=\frac{1-e^{-2c}}2,\qquad A(c)=1-e^{-c},\qquad
 I_c=[a(c),A(c)].
```

**Theorem 1 (the entire occupancy interval).** Suppose $`c_n\to c\in(0,\infty)`$, $`n\to\infty`$, and $`r\ge1`$ is fixed.

**(i)** Under any sequence of admissible laws,

```math
E\,{\rm dist}(D/N,I_c)\longrightarrow0 .             \tag{1}
```

Every probability law on $`I_c`$ occurs as a limit in distribution of $`D/N`$.

**(ii)** Choose a uniform origin and a uniform ordering of the $`n`$ axes, independently of each other and of the table. Read the field of counts in these coordinates. It is tight on every fixed finite subcube. Every subsequential limit on
$`G=\bigoplus_{j\ge1}\mathbb F_2`$ is as follows: take a symmetric random variable $`\Theta\in[-c,c]`$ and, conditional on it, independent Poisson counts of means

```math
c+(-1)^{|v|}\Theta,\qquad v\in G.           \tag{2}
```

Here $`|v|`$ is the number of nonzero entries. All such local laws occur.

**(iii)** There exists a computable nondecreasing integer function $`R(n)\to\infty`$ for which (1) and the assertion about all possible laws of $`D/N`$ remain true for $`1\le r\le R(n)`$.

We give no useful growth rate for $`R`$. In contrast, our correction for the **upper** bound in Theorem 2 below works without a slowness condition.

When $`n=2^m`$, the rows can be indexed by input strings of length $`m`$; a table is the truth table of a map to $`b`$ bits. A Boolean gate of fan-in at most two costs one; constants, wires and fan-out are free. Write $`s(m,b,k)`$ for the least possible **maximum**, over the support of an admissible law, of the minimum cost of the corresponding map. There is no sampling charge or requirement of a common seeded circuit. For $`r\ge1`$ put $`l=2^{r-1}`$ and let $`f_l`$ be linear on successive unit intervals of $`[0,\infty)`$, with

```math
f_l(j)=l[1-(1-1/l)^j]\qquad(j=0,1,\ldots),\qquad
      B_r(c)=2^{-r} f_l(2^r c) .                                     \tag{3}
```

Use $`0^0=1`$. Thus $`B_1(c)=\min(c,1/2)`$, and $`B_r\to a`$ uniformly on compact c-intervals as $`r\to\infty`$, directly by the exponential limit.

**Theorem 2 (support cost).** Suppose $`n=2^m\to\infty`$, $`c_n\to c\in(0,\infty)`$.

* For every sequence $`1\le r\le n-2`$,

```math
s(m,b,n-r)/N\le B_r(c_n)+o(1).                       \tag{4}
```

* For $`1\le r\le R(n)`$,

```math
s(m,b,n-r)/N\ge\max\{a(c_n),\min(c_n,2^{-r})\}-o(1).
                                                                        \tag{5}
```

In particular the limit is $`a(c)`$ if $`r\to\infty`$ in this range. It is $`\min(c,1/2)`$ for $`r=1`$, and c whenever $`r`$ is fixed and $`c\le2^{-r}`$.

Already with one omitted row the typical lower endpoint is **strictly** below the best worst-case asymptotic cost for every fixed positive c. We do not claim that (4) is sharp for all fixed $`r\ge2`$. If no row can be omitted, the law is the uniform table law and the limit of $`s/N`$ is $`\min(c,1)`$.

The model for cost is also used in [*The cost of short outputs at the last orders of independence*](the-cost-of-short-outputs-at-the-last-orders-of-independence.md), whose coarse upper and lower bounds are of order N for fixed r and positive limiting c. For context on bounded independence and circuits see [Brehm, Ishai and Resch](https://arxiv.org/abs/2606.07009). On infinite cubes we mean invariance under translations and permutations of the axes, not all invertible affine changes; compare [Austin](https://arxiv.org/abs/0808.2268) for the general exchangeability setting. No structural result on exchangeable arrays, or earlier circuit bound, is assumed.

## 2. A field with independent face sums

For a finite set of axes S let $`G_S`$ be their span in G. The parallel S-faces are its cosets. Say a field on G is **cube-invariant** if its law is invariant under all translations and all finite permutations of the axes.

**Theorem 3.** Let $`X=(X_v)_{v\in G}`$ be a cube-invariant field of nonnegative integer counts. For every set S of r axes suppose the sums

```math
X(C)=\sum_{v\in C}X_v,\quad C\in G/G_S         \tag{6}
```

are independent Poisson variables of mean $`2^r c`$. Here $`r\ge1`$ is finite, $`0<c<\infty`$. There is no independence assumption across different S. Then the law of X is exactly a mixture (2). Conversely every such mixture has the stated property.

We work on the canonical probability space of the field. Write $`T_i`$ for translation by the i-th basis vector, acting on real $`L^2`$ by composition. These are commuting self-adjoint isometries. Let $`T_U=\prod_{i\in U}T_i`$. There is a weak operator limit

```math
T_i\longrightarrow P .                     \tag{7}
```

Indeed for any two cylinder functions the matrix coefficient is constant once i is outside the finite set of axes used by their arguments. Approximation gives (7). Thus P is a self-adjoint contraction and commutes both with translations and with finite permutations. All finite products of the counts have moments of every order: each count is dominated by one of (6), and by Hölder any finite sum of individual counts has exponential moments of all orders.

Call $`L_0=\ker(1-P^2)`$. It consists precisely of those f for which $`T_i f\to Pf`$ **strongly**. In fact equality of the norms of f and Pf is equivalent both to strong convergence and to membership in this kernel, by positivity of $`1-P^2`$. It is $`L^2(\mathcal A)`$ for a sigma field $`\mathcal A`$, and $`J=P|_{L_0}`$ acts there as a probability-preserving involution. Here is a direct justification. The constants belong to $`L_0`$, which is closed and stable under P. Bounded Lipschitz functions of finitely many of its elements are in $`L_0`$ by strong convergence; J acts on them by applying the function after J. This passes to all bounded Borel functions by the monotone class theorem and second-norm convergence. The indicators in the space thus define a sigma field, up to completion, and all its elements as functions are measurable for that field. Integrals are preserved by (7). Both $`\mathcal A`$ and its orthogonal projection are equivariant under the given symmetries. Also, for bounded $`h\in L_0`$ and bounded g,

```math
P(gh)=(Pg)(Jh).                             \tag{8}
```

Use (7) on g and strong convergence on h, testing first against bounded variables. We can also use (8) with unbounded functions having all finite moments: P contracts every finite $`L^p`$ norm for $`p\ge2`$, by weak convergence tested against bounded functions and duality. Truncation and Hölder now suffice. In particular $`L_0`$ is closed under products that are square integrable by this argument.

We need more than knowledge of second moments of X.

**Lemma 4.** $`P L^2\subset L_0`$. Consequently $`P^2`$ is the orthogonal projection onto $`L_0`$, and $`P=J E(\,\cdot\mid\mathcal A)`$.

*Proof.* We prove $`P f\in L_0`$ for monomials in the field by induction on the degree d. It holds for constants. Fix $`f=\prod_{a=1}^d X_{v_a}`$, allowing repetitions. Choose a fresh set S of r axes outside all the $`v_a`$. In

```math
M_S=\prod_{a=1}^d \sum_{U\subseteq S} T_U X_{v_a}
```

each factor is a face sum. The translates $`T_i M_S`$ for fresh i are independent and identically distributed, even if some of the faces within the product coincide: different fresh i use disjoint families of parallel faces. Their centered versions are mutually orthogonal, so $`PM_S=E M_S`$.

Test $`PM_S`$ against $`z\in L_0^\perp`$ fixed by all permutations outside a finite set of axes. Such tests are dense in $`L_0^\perp`$: project cylinder functions off $`L_0`$. Keep S outside this set too. In expanding $`M_S`$, the terms choosing the same U in every factor give $`\prod_{i\in S}(1+T_i) f`$. Every other term has a splitting coordinate $`j\in S`$: its form is

```math
g\,T_j h,
```

where g and h involve only the other axes and have degrees strictly less than d. We show its individual pairing with $`Pz`$ vanishes. Hold the other $`r-1`$ axes fixed and let j go to infinity. By permutation invariance of $`Pz`$ off the specified finite set, this leaves the pairing unchanged. By (7) its limit is the pairing of $`Pz`$ with $`gPh`$; indeed one can first truncate g, then remove the truncation by Hölder using fourth moments. But

```math
P(gPh)=(Pg)J(Ph)\in L_0
```

by (8) and induction. This proves the vanishing. Taking this limit separately for each mixed term avoids imposing incompatible orders on the splitting coordinates.

The remaining pairing is zero for every such S. Send the axes of S to infinity in successive weak limits, obtaining

```math
\langle z,(1+P)^r P f\rangle=0.
```

It follows that $`(1+P)^r Pf\in L_0`$. On $`L_0^\perp`$ the self-adjoint operator $`1+P`$ has trivial kernel since its null vectors would belong to $`L_0`$. This proves the induction. Polynomials are dense: on a finite list of sites, a square-integrable variable orthogonal to the monomials has a vanishing exponentially weighted transform by the exponential moments and Taylor expansion, hence vanishing conditional expectation given those sites by uniqueness of the generating function. Exhaust G. Now $`P^3=P`$ and the conclusions follow. $`\square`$

## 3. Descending from faces to sites

Write $`\Pi=P^2=E(\,\cdot\mid\mathcal A)`$. First, any square integrable variable measurable just from the parallel sums (6), for fixed S, has $`\Pi f=Ef`$. For functions of finitely many such sums use the fresh orthogonal translates as in Lemma 4 to get $`P f=Ef`$; then approximate. In particular these full parallel arrays remain independent Poisson **conditionally** on $`\mathcal A`$.

Let $`m_0=\Pi X_0`$. It is fixed by every permutation of the axes. Since $`T_i m_0\to Jm_0`$ strongly and the norm of their difference does not depend on i, $`T_i m_0=Jm_0`$ for every i. Commuting with J gives $`T_i Jm_0=m_0`$. Thus $`\Pi X_v`$ equals $`m_0`$ at even sites and $`Jm_0`$ at odd sites. Summing over an r-face gives

```math
m_0+Jm_0=2c .                              \tag{9}
```

Consequently every positive-dimensional face of dimension t has conditional expected count $`2^t c`$. The calculation was for the permutation-invariant $`m_0`$; we do not assume all of $`L_0`$ is fixed by even translations.

We recall the short generating-function argument for the Poisson decomposition property (Raikov's theorem in this nonnegative integer setting). If independent nonnegative integer vectors have sum with independent Poisson coordinates, each vector itself has independent Poisson coordinates, allowing zero means. Indeed the joint probability generating functions are entire, since the total of the sum has exponential moments, and their product is an exponential of an affine function. Each is zero-free. Restrict either function to $`z\mapsto z u`$ with arbitrary fixed complex vector u. It has an entire logarithm whose real part on $`|z|=R`$ is bounded above by $`C_u(1+R)`$, by the same exponential moments of the sum evaluated at $`\max(1,R\max_i|u_i|)`$ as generating variable. The average of the real part is fixed at its central value; hence the mean of its absolute value is $`O_u(1+R)`$. Its Fourier coefficients give the Taylor coefficients of the logarithm in each degree $`j\ge1`$, up to the factor $`R^j/2`$; those with $`j\ge2`$ vanish on letting R increase. Applying this on each line, using the same logarithm near the origin, gives an affine logarithm in all variables. Its linear coefficients are nonnegative by the probabilities in degree one, and normalization gives the assertion.

Now suppose for some $`0\le t<r`$ that the conditional parallel arrays in dimension $`t+1`$ are independent Poisson with deterministic means $`2^{t+1}c`$. Fix t axes and finitely many distinct parallel faces $`C_1,\ldots,C_d`$ of those axes (sites if $`t=0`$). For a vector p of rationals in $`(0,1)`$ write

```math
f=\prod_{a=1}^d p_a^{X(C_a)},\qquad \Psi=\Pi f .
```

For every fresh i we know the conditional expectation of $`f T_i f`$: the pairs constitute distinct parallel faces in dimension $`t+1`$. Taking the weak limit against all bounded $`\mathcal A`$-measurable tests and using Lemma 4 gives

```math
\exp\left(2^{t+1}c\sum_a(p_a-1)\right)
                 =\Pi(f\,P f)=\Psi\,(J\Psi).                        \tag{10}
```

Both factors on the right are probability generating functions pointwise outside a common null set. Indeed take the countable array of conditional probabilities for the vector of sums. J sends it to a nonnegative array with total one, by order preservation and $`L^2`$ continuity on bounded increasing partial sums. Apply it also to the generating series. Equality holds simultaneously for the indicated countable set of p, hence throughout the open real unit cube by continuity. The decomposition property applies. Thus the conditional law of the t-face counts is product Poisson. For $`t\ge1`$ the means are deterministic by (9), so we can continue the descent. At $`t=0`$ we obtain (2) with $`\Theta=m_0-c`$. This variable is symmetric by (9) and invariance of integrals under J; both means are nonnegative. This proves necessity. Sufficiency is immediate by summing independent Poisson variables conditional on the parameter: every positive-dimensional face balances the two parities, so that the resulting law in (6) no longer depends on the parameter. This proves Theorem 3.

## 4. From finite projections to the occupancy interval

On a finite table, select the origin and order the axes as in Theorem 1. The resulting count field has the finite invariances and the same D. A fixed set S of r axes leaves, on deletion from the table, exactly $`k`$ independent uniform rows. Hence the array of S-face sums is multinomial from b independent choices of $`N/2^r`$ equally likely cells. Any fixed finite set of distinct cell counts converges jointly to independent Poisson variables of mean $`2^rc`$; for instance use the generating function. Counts themselves are tight on fixed subcubes, already by their bounded expectations. Along every subsequence take a further diagonal subsequence with convergent finite-dimensional laws. Consistency gives a cube-invariant field on G satisfying (6). Theorem 3 gives the asserted local limit classification.

For the global statistic, put

```math
Z_d=2^{-d}\sum_{v\in G_d}{\bf1}_{X_v>0},\qquad d\le n ,
```

using the first d axes in the randomly chosen coordinates. Conditional on the table, $`E Z_d=D/N`$ by uniform translation. Distance to a closed interval is convex. In a local limit (2), for $`d\ge1`$ the conditional mean of $`Z_d`$ given $`\Theta`$ is $`1-e^{-c}\cosh\Theta\in I_c`$, and its conditional variance is at most $`2^{-d}/4`$. By Jensen and local convergence, the upper limit of the left side of (1) along that diagonal subsequence is at most $`2^{-d/2}/2`$. Let d increase. This proves (1) without assuming convergence to a spatially constant choice of parity bias on each finite sample.

For attainability, choose any symmetric $`\Theta`$ supported on $`[-c,c]`$ and, conditional on it, independently sample all b columns with probabilities

```math
p_v=N^{-1}\big(1+(-1)^{|v|}\Theta/c\big).
```

Deleting even one row makes every column uniform on the remaining rows independently of $`\Theta`$; hence this works for every $`r\ge1`$. The local limit is (2) by multinomial convergence, also after random translation since the mixing law is symmetric. The conditional mean of $`D/N`$ tends to $`1-e^{-c}\cosh\Theta`$, by summing $`1-(1-p_v)^b`$, and its conditional variance tends to zero by the bounded differences inequality, or by pairwise nonpositive covariance of the occupancy indicators. Every distribution on $`I_c`$ is obtained by choosing $`|\Theta|`$ via this continuous decreasing bijection and taking a fair sign.

## 5. A computable range of omitted rows

Here are details giving effectivity without a rate in Theorem 3. Use total variation distance in the convention $`\sup_B|\mu(B)-\nu(B)|`$. For an integer $`j\ge2`$ we will compute $`n_j`$ such that whenever $`n\ge n_j,\ 1\le r\le j,\ c_n\in[1/j,j]`$, the expectation in (1), with $`I_{c_n}`$, is at most $`3/j`$.

For $`d>j`$ take a rational grid on $`[1/j,j]`$ of mesh at most $`2^{-2d}`$ including both endpoints. For each grid point q and $`1\le r\le j`$ consider laws on
$`\{0,\ldots,d\}^{G_d}`$, invariant under translations and permutations of the d axes. These are finite lists of probabilities. In each parallel family of r-faces require the joint law of the sums, each clipped at d, to be within $`1/d`$ of a rational reference law. Take the latter within $`1/(10d)`$ of the product of $`2^{d-r}`$ independent Poisson variables of mean $`2^r q`$, clipped at d. Such a rational approximation is computable by the exponential series and rounding with an explicit error budget. These are rational linear constraints: sum over each event, or use auxiliary variables for absolute differences. Maximize the expectation of

```math
{\rm dist}(Z_d,I_q)                                 \tag{11}
```

using rational approximations to its finitely many entries to within $`1/(10d)`$. A feasible law is obtained by clipping independent Poisson counts of mean q at all sites: clipping summands at d does not change the sum clipped at d. All these finite linear programs can be solved exactly over the rationals.

Search d until all the maxima in this test are at most $`1/j`$. To see termination, suppose the contrary and let d increase, taking violating laws with r fixed along a subsequence and q tending to some c in this compact interval. Restrictions to each fixed subcube are tight because the individual counts are bounded by clipped parallel face sums, whose laws are within $`2/d`$ of the specified clipped Poisson laws. Any limiting field satisfies (6): in each fixed finite set of faces the clipping ceases to matter in the limit by tightness, and the total variation errors tend to zero. Therefore the limit is (2). By finite translation invariance and Jensen, the expected distance in (11) is bounded above by the same expression with $`Z_l`$ in place of $`Z_d`$, for every $`1\le l\le d`$: average over all translates of the l-cube. Pass to the limit for fixed l and then let l grow as in §4. Since $`I_q`$ varies continuously, the expectation tends to zero, a contradiction.

Fix the successful d. Given a true table, symmetrize as before and restrict to the d-cube, clipping counts at d. Each of the $`2^{d-r}`$ cells in a parallel r-family receives probability $`2^r/N`$ per column in the projected multinomial. Their joint count law is within

```math
2b(2^d/N)^2
```

of independent Poisson counts of those same means $`2^r c_n`$. Indeed couple the total in those cells, binomial with success probability $`p=2^d/N`$, to a Poisson of mean $`bp`$, by coupling the b Bernoulli trials to independent Poisson variables of mean p, at individual error at most $`2p^2`$. Given the total, the allocations within the cells coincide in law. Replacing $`c_n`$ by the nearest q changes the product law by at most $`2^d|c_n-q|`$, by adding independent Poisson increments. Thus for sufficiently large computable $`n_j\ge d`$ the total error including the rational reference error is at most $`1/d`$; use $`2j\,2^{2d-n_j}+2^{-d}+1/(10d)\le1/d`$. The law passes the test. The endpoints of I are 1-Lipschitz, and clipping preserves occupancy. Jensen as in §4 now gives the asserted $`3/j`$.

Take $`n_j`$ strictly increasing and $`R(n)`$ the largest such j with $`n_j\le n`$, or one if there is none. This completes Theorem 1. The finite search is merely to obtain a computable diagonal; it is not intended as a practical algorithm.

## 6. Exact correction of a worst-case event

The number of distinct output columns of a circuit is at most the gate count plus $`m+2`$. Conversely any prescribed list of D different columns, in any order and with arbitrary multiplicities, can be furnished at cost

```math
D+O(\sqrt N+n).                             \tag{12}
```

Compute all singleton indicators on the n inputs in $`O(n)`$ gates by extending successive prefixes with the next bit or its negation. Within each half of the inputs precompute the indicators of all subsets, adding one singleton at a time from a previously computed subset. The two lists have size $`2\sqrt N`$. Each full column is then one OR. This proves the claim about $`r=0`$, since every table is then mandatory. For $`r\ge1`$, the lower bound (5) follows from (1) and the fact that on any k specified rows a subtable with $`\min(b,2^k)`$ distinct columns has positive probability. The assertions about $`r=1`$ or $`c\le2^{-r}`$ use $`f_l(x)=x`$ on $`[0,1]`$ and $`f_1(x)=\min(x,1)`$.

For the upper bound, one cannot just take a high probability set of tables; conditioning can change the law on the tested rows. We record the correction in a general form.

**Lemma 5.** On a finite abelian group with uniform probability, let $`P_1,\ldots,P_H`$ be conditional expectations given the cosets of respective subgroups, with $`H\ge1`$. For an event E suppose

```math
\|P_j {\bf1}_E\|_\infty\le\eta\quad(1\le j\le H),\qquad
                      (2^H-1)\eta<1/2 .
```

Then some probability density supported outside E has conditional expectation one under every $`P_j`$.

*Proof.* The projections commute, since each averages translates over a subgroup. Set $`P=1-\prod_j(1-P_j)`$ on functions, so $`P_jP=P_j`$. Expand by inclusion-exclusion. Each nonempty product applied to $`{\bf1}_E f`$ has uniform norm at most $`\eta\|f\|_\infty`$, by first applying any one member of the product. Thus $`Bf=P({\bf1}_E f)`$ has operator norm less than $`1/2`$ in the uniform norm. The solution $`g=\sum_{s\ge0} B^s{\bf1}`$ to $`g={\bf1}+Bg`$ has $`\|g-{\bf1}\|_\infty<1`$, so is positive. The desired density is $`{\bf1}_{E^c}g`$; its conditional expectations are one by the equation for g. $`\square`$

Take the group of b-tuples of even-parity words with its uniform law. Projection onto each choice of k rows is a homomorphism onto the full subtable group, since $`r\ge1`$. Thus its conditional expectation is one of the operators in Lemma 5. Conditional on any particular projected subtable, the completions of the b columns are independent and uniform, each among $`l=2^{r-1}`$ extensions of its visible word. If the visible multiplicities are $`b_w,\ w\in\mathbb F_2^k`$, then

```math
E[D\mid\text{subtable}]=\sum_w f_l(b_w)
                 \le 2^k f_l(b/2^k)=N B_r(c_n).                      \tag{13}
```

Here we use concavity of the piecewise linear function in (3), also valid for $`l=1`$.

Changing one completion changes D by at most one. For $`\epsilon=n^{-1/10}`$ the conditional probability of

```math
E=\{D>N(B_r(c_n)+\epsilon)\}
```

is at most $`\exp(-2\epsilon^2 N^2/b)`$ by bounded differences, uniformly over **all** subtables, including those having very small original probability. For example expose completions successively; the martingale increments have conditional ranges of length at most one, so their exponential moments are at most $`\exp(t^2/8)`$ at argument t, giving the bound by optimization. The number H of row sets is at most $`\binom n{\lfloor n/2\rfloor}=O(N/\sqrt n)`$. Since $`b/N`$ stays bounded, the strict numerical condition of Lemma 5 holds for all large n. Use its density. All required subtable laws remain exactly uniform, and every remaining table has cost at most the right side of (13) plus $`\epsilon N+O(\sqrt N+n)`$ by (12). This proves (4) and Theorem 2.

## 7. Two outer regimes and an open gap

For comparison, if $`1\le r=o(n)`$ there is a short proof that

```math
\frac{s(m,b,n-r)}N\ \longrightarrow\ \frac12
                      \quad\text{when }b/N\to\infty .
```

The upper bound follows by using even columns and (12). For the lower bound let $`\mu`$ be the empirical probability of the b words in a table and $`\widehat\mu(w)=\sum_v\mu(v)(-1)^{w\cdot v}`$. On $`1\le|w|\le k`$ the expected square is $`1/b`$. Nonnegativity of the expected autocorrelation averaged over one bit flip gives

```math
\sum_w(1-2|w|/n)E|\widehat\mu(w)|^2\ge0
```

by expanding the characters. Put $`q=1-2r/n>0`$ for n large and $`H_*=\#\{w:|w|>k\}`$. The weights $`1-2|w|/n`$ sum to zero, and on the high levels they are at most $`-q`$. Thus

```math
\begin{split}
    \sum_{|w|>k} E|\widehat\mu(w)|^2
      &\le q^{-1}(1-1/b+H_*/b),\\
    N E\sum_v\mu(v)^2
      &\le \frac{N}{b}+(1+q^{-1})(1-1/b)+(q^{-1}-1)H_*/b.             \tag{14}
 \end{split}
```

The second line is Parseval after restoring the low levels. It suffices since $`H_*/N\to0`$. Cauchy gives the lower bound on the number of distinct words in some table.

The same calculation yields $`s(m,b,n-r)\sim b`$ for $`\sqrt N=o(b)`$, $`b=o(N)`$, $`r=o(n)`$, using (12). At the intervening scale $`b\sim cN`$, however, it gives just $`s/N\ge c/(1+2c)-o(1)`$, strictly below $`a(c)`$. Indeed $`e^{2c}>1+2c`$. The rigidity argument uses joint laws beyond autocorrelations.

For fixed $`r\ge2`$ and $`c>2^{-r}`$, it remains to decide how much a very unlikely subtable can increase the necessary support cost over (1). At the other extreme it would be useful to determine up to what growth of r the interval in (1) is still forced.
