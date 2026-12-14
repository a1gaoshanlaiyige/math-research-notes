# Birthday collisions with almost all rows independent
## A Poisson completion theorem without translation invariance

*内部候选证明。未经外部评审或机器形式化，不作优先性主张。*

有 $`n`$ 行的二进制随机表，列数约为 $`2^{n/2}`$。任意删掉固定的 $`r`$ 行，剩下的所有比特都精确独立、均匀。两列在原表上完全一样，算一次碰撞。在这个生日问题的临界尺度，只漏查一行会有多大影响？

没有碰撞的概率，恰好夹在两个熟悉的生日问题之间：一个用全部字，另一个只用偶校验字。可是，**碰撞次数本身甚至可以不是混合泊松分布**。我们给出一族可逐张有限表核对的例子。有时它比上述两种独立抽样都更少发生两次以上的碰撞。

能保留下来的精确结论是一条可加的律：在任何极限上，用表给出的一个标量选择均值，补上一笔条件泊松噪声，就得到通常的泊松分布。同一笔账还可以同时处理若干种指定差值。关键是差值的零点有特殊地位，不能把原点随机平移。

## 1. The result for tables

Write

```math
N=2^n,\qquad \lambda_n=\binom b2/N\longrightarrow\lambda\in(0,\infty),
 \qquad k=n-r ,
```

where $`n\to\infty`$ and $`r\ge1`$ is fixed. An admissible $`n\times b`$ binary table is a random table whose restriction to any k rows is uniform on all $`2^{kb}`$ subtables. The full columns are $`F_1,\ldots,F_b\in\mathbb F_2^n`$. For a word v put

```math
X_v^{(n)}=\#\{i<j:F_i+F_j=v\},\qquad
 H_n=\sum_{|w|>k}\left|b^{-1}\sum_{j=1}^b(-1)^{w\cdot F_j}\right|^2.   \tag{1}
```

The weight $`|w|`$ counts nonzero entries. In particular $`X_0^{(n)}`$ counts equal pairs; with probability tending to one no three columns coincide. For one omitted row, $`H_n`$ is the squared excess of the fraction of even columns over the fraction of odd ones.

Independently order the rows at random and read the difference marks v in that order, padding them by zeros. This convention has no effect on zero, or on $`H_n`$. The set of limiting marks is

```math
G=\bigoplus_{i\ge1}\mathbb F_2,
 \qquad \sigma_v=(-1)^{|v|}.
```

**Theorem 1 (one parameter for all differences).** The variables in (1) are jointly tight on any fixed list of marks. In any subsequential limit $`(X,H)`$, we have $`0\le H\le1`$ almost surely. Conditional on this entire pair, generate independent Poisson counts $`Z_v`$ of means

```math
\lambda(1-\sigma_v H).
```

Then **unconditionally**

```math
(X_v+Z_v:v\in G)
                    \quad\text{are independent }{\rm Poi}(2\lambda). \tag{2}
```

The same conclusion holds for a limit on a finite list, restricted to that list. In particular any pairing of distinct even marks with distinct odd marks gives independent sums, each $`{\rm Poi}(2\lambda)`$, without adding any noise. This last statement concerns disjoint pairs and does not require the paired marks to be adjacent.

Equivalently, for finitely many $`z_v\ne1`$, $`0\le z_v\le1`$, we have

```math
E\left[\prod_v z_v^{X_v}
         \exp\left(-\lambda H\sum_v\sigma_v(z_v-1)\right)\right]
                       =\exp\left(\lambda\sum_v(z_v-1)\right).         \tag{3}
```

Use $`0^0=1`$. The result is not conditional independence of the original counts given H. For example one necessary condition on the count at zero is that it can be completed to a Poisson count of mean $`2\lambda`$ by adding a Poisson count with a **possibly dependent choice of mean** in $`[0,\lambda]`$.

**Corollary 2 (sharp intervals).** Every limit of the no-collision probability belongs to

```math
[e^{-2\lambda},e^{-\lambda}],                       \tag{4}
```

and every point occurs. More generally for $`0\le z\le1`$ the exact interval of limits of $`E z^{X_0^{(n)}}`$ is

```math
[e^{2\lambda(z-1)},e^{\lambda(z-1)}].
```

For the mean count it is $`[\lambda,2\lambda]`$. At either extremal mean the entire limiting field is independent Poisson with means $`\lambda(1+\sigma_v H)`$, where H is zero at the lower mean and one at the upper.

Indeed (3) and boundedness of H give the transform bounds; (2) gives $`E X_0=\lambda(1+E H)`$. Uniform integrability follows from §2. Deterministic H in (3) gives the product law. For sharpness take the columns independently with

```math
\Pr(F_i=v)=N^{-1}(1+\rho\,\sigma_v),\qquad 0\le\rho\le1.
```

This is admissible even for $`r=1`$. Then $`H_n\to\rho^2`$ in probability by a variance calculation for each character: there are $`O_r(n^{r-1})`$ terms, and only the all-ones character can have nonzero mean. This also realizes arbitrary mixtures of these product laws by randomizing $`\rho`$ first.

**Theorem 3 (a non-mixture).** For every $`\lambda>0`$ there are admissible tables, already at $`r=1`$, for which the limiting probability generating function of the count at zero is

```math
\exp(2\lambda(z-1))+
          \frac43\lambda e^{-\lambda}z\,[1-\exp(\lambda(z-1))].     \tag{5}
```

This law is not a mixed Poisson law. For $`\lambda\ge3`$ its probability of two or more collisions is strictly below both Poisson benchmarks of Corollary 2.

The field argument below is related to [*Poisson faces and the number of distinct truth columns*](poisson-faces-and-the-number-of-distinct-truth-columns.md), which concerns occupancy at the much larger scale $`b\asymp N`$. For occupancies one can randomize the origin. For differences this would erase the distinction between equality and inequality. In §§3–5 we prove a separate infinite-cube theorem using only permutations, with a bounded martingale in place of a translation-invariant Hilbert space. No result from the occupancy problem is needed.

## 2. What survives projection

We first record the elementary part of the limit theorem. Project away any fixed r coordinates. Each of the b projected words is independent uniform on a group of order $`N/2^r`$. Counts of pairs with any fixed finite set of distinct projected differences converge jointly to independent Poisson variables of mean $`2^r\lambda`$, with convergence of all joint moments.

For clarity expand a joint factorial moment by choosing pairs. A pair cannot occur twice: its difference cannot take two distinct values, and within one count the factorial chooses distinct pairs. If the graph of chosen pairs has h vertices and a connected components, its constraints have probability either zero or $`(N/2^r)^{a-h}`$, since one value in each component suffices. For fixed order there are $`O(b^h)`$ possible labelings. If any component has at least three vertices, its contribution is $`O(N^{a-h/2})=o(1)`$. The terms of order l consisting of disjoint pairs give

```math
\frac{(b)_{2l}}{2^l}(2^r/N)^l\longrightarrow(2^r\lambda)^l ,
```

with $`(b)_j`$ falling factorials. These moments determine the claimed law, for example by the exponential series applied to any subsequential limit. Projected triples of identical columns have probability $`O_r(b^3/N^2)=o(1)`$ of occurring. In particular the same holds without projection.

Each individual count is dominated by the corresponding projected count, so its moments of every fixed order are uniformly bounded. Choose a further diagonal subsequence whenever necessary. In every limiting field, for any set S of r axes, the sums over parallel S-faces are independent Poisson with mean $`2^r\lambda`$. Here a face means a coset of the span of those axes. The field is invariant under finite permutations of the axes.

We will need the following additional information specific to differences:

```math
H_n\ge0,\qquad \|(H_n-1)_+\|_2\longrightarrow0,\qquad
 \frac1n\sum_{i=1}^n X_{e_i}^{(n)}
               =\lambda_n(1-H_n)+o_{L^2}(1),                        \tag{6}
```

where $`e_i`$ is the i-th unit vector.

**Proof.** Denote by $`U_w`$ the squared empirical coefficient in (1) and put $`p_w=1-2|w|/n`$. Character orthogonality gives

```math
\frac{2N}{b^2n}\sum_{i=1}^n X_{e_i}^{(n)}=\sum_{w}p_w U_w .
```

There are no diagonal pairs at a one-bit difference. Among the nonzero visible characters $`1\le |w|\le k`$, we claim

```math
\sum_{w\ {\rm visible}}p_w(U_w-1/b)=o_{L^2}(1).         \tag{7}
```

It is not enough to use their individual second moments, and they need not be pairwise orthogonal over this whole range.

Take a uniform k-subset K of the axes. The chance it covers the support of w is

```math
\pi_w=\binom{n-|w|}r/\binom nr .
```

Average the sum in (7) over the covered nonzero characters only, with each summand divided by $`\pi_w`$; the result is (7)'s left side. For fixed K the centered squares there are orthogonal with variance at most $`2/b^2`$. Indeed each character yields independent fair signs over the columns, and two different nonzero covered characters give independent sign arrays. Jensen now bounds the second moment in (7) by

```math
\frac2{b^2}\sum_{w\ {\rm visible}}\frac{p_w^2}{\pi_w}=o(1).
```

For $`|w|\le3n/4`$ use $`\pi_w\gg_r1`$ and $`\sum p_w^2=N/n`$. Above that cutoff there are exponentially few characters relative to N by the binomial tail bound, and $`\pi_w^{-1}=O_r(n^r)`$.

The deterministic contribution of the visible means is $`O_r((1+n^{r-1})/b)`$, since $`\sum_w p_w=0`$. The zero character contributes one. The remaining sum is $`-H_n+O(r H_n/n)`$. Since the left side is nonnegative, first $`H_n\le(1+o_{L^2}(1))/(1-2r/n)`$; substituting back gives (6). $`\square`$

## 3. A rooted cube and fresh directions

Here is the infinite statement used for Theorem 1. In it $`T_v X`$ means the field with entries $`X_{u+v}`$. Our assumptions do **not** imply invariance under $`T_v`$. For a set of axes S we use the same letter for the word with that support, and write $`T_i`$ for $`T_{e_i}`$ when i denotes one axis.

**Theorem 4 (rooted face sums).** Suppose a field of nonnegative integer counts X on G has a law invariant under finite permutations of the axes. For each set S of r axes, the parallel sums are independent $`{\rm Poi}(2^r\lambda)`$. Then:
* For every positive dimension $`t\le r`$, the parallel sums for any fixed t axes are independent $`{\rm Poi}(2^t\lambda)`$.
* There is a permutation-invariant random variable $`m\in[0,2\lambda]`$ such that

```math
m=\lim_{h\to\infty} h^{-1}\sum_{i=1}^h X_{e_i}
                 \quad\text{in second norm}.                       \tag{8}
```

Given X, add independent Poisson counts of means m at even sites and $`2\lambda-m`$ at odd sites. The resulting field is iid $`{\rm Poi}(2\lambda)`$ without conditioning.

In fact the empirical law on a fixed pattern shifted away from the root is a product law given the parameter, as made precise below.

For a cylinder function f (a function of finitely many counts), choose a finite axis set D supporting all its sites. We use monomials and bounded cylinder functions. For a fixed word v and $`a\ge1`$, put

```math
M_a(f;v)=\lim_{h\to\infty}
        \mathop{\rm av}_{|U|=a} f(T_{v+U} X),                      \tag{9}
```

where U ranges over sets from the first h axes excluding D and the support of v. Write $`M_a f=M_a(f;0)`$. Always excluding any further fixed finite set makes no difference. Importantly we define (9) for each v on the original probability space; we do not transport an almost sure equality by a change of root.

Here are some details about the averages we will use.

1. Every count is dominated by a face sum, so its exponential moments of all orders are bounded uniformly in the site. This gives all fixed moment bounds for such f, uniformly over translations. The limit (9) exists in every fixed finite norm. For second norm take two sample averages with increasing cutoffs. In each of their three second products almost all pairs of sets are disjoint as the smaller cutoff increases; for disjoint choices the expectation is constant by permutation invariance. This proves the Cauchy criterion, and higher moments follow by interpolation.
2. The limit is invariant under all permutations fixing D and the support of v. We can test identities in (9) against any bounded cylinder variable Z. In the resulting expectations the new axes may be taken anywhere outside the fixed supports, including that of Z, provided all fresh choices are distinct. More generally, with several blocks of fresh axes we can take such **tested** limits in any order: the scalar expectation on disjoint fresh labels is constant, and averaging one block at a time just evaluates it. When inner limits are multiplied by other factors held fixed use the norm convergence above and Hölder. This reasoning applies also to averages already in (9) by first averaging their own auxiliary labels. Equivariance of (9) under permutations follows by the same norm argument.
3. For bounded cylinder f, the limits $`M_a`$ give probability kernels on any finite vector of counts, or face sums. Indeed take the indicator of each value. The resulting nonnegative masses sum to one almost surely by boundedness of the partial sums by one and uniform tightness. Integrating bounded functions or fixed powers against these masses gives (9), by truncation and the moment bounds. We take countably many simultaneous versions whenever needed.

The main stabilization property is this one:

```math
\begin{split}
 M_{a+2}(f;v)&=M_a(f;v) &&(a\ge1),\\
 M_1(f;v+U)&=M_{1+|U|}(f;v)
             &&(U\text{ disjoint from the fixed supports}).         \tag{10}
 \end{split}
```

In the second line the fixed supports are D and that of v. Unlike (9) there is **no average over U** in that line. We prove (10) first for monomials, and hence for the generating functions needed below.

## 4. A difference equation and a bounded martingale

**Averaged stabilization.** Induct on the degree of the monomial f, the constant case being immediate. At a given degree assume both lines of (10) at every lower degree, at every v. Write

```math
f(X)=\prod_{j=1}^d X_{v_j}.
```

For fixed v choose a fresh set S of r axes and a disjoint fresh set U of a axes with $`a\ge1`$. Form

```math
\prod_{j=1}^d \sum_{I\subseteq S} X_{v+U+v_j+I}.            \tag{11}
```

For fixed S the fresh-U average of this product is a deterministic constant, independent of a. Indeed different fresh U give disjoint lists of parallel faces, so the products are independent and have the same moments. Repetitions among the $`v_j`$ do not matter. This step uses $`a\ge1`$; it need not hold at $`a=0`$.

Pair with a bounded cylinder variable Z, keeping all fresh axes outside its support too. In the expansion, terms choosing the same I in every factor, summed and averaged over U and S, give

```math
\sum_{j=0}^r\binom rj E[Z M_{a+j}(f;v)].       \tag{12}
```

We claim that the aggregate contribution of the other terms to the tested expectation depends on a only through its parity.

Indeed label the r axes in order, and fix a term whose pattern is not constant across factors. Choose one splitting axis i from S. With the other $`r-1`$ axes temporarily fixed, the term has the form

```math
g(T_{v+U}X)\, h(T_{v+U+e_i}X),
```

where g,h are monomials of smaller degree involving only D and the other fixed axes. Hold U fixed and average i first in the scalar pairing. The h-factor is replaced by $`M_1(h;v+U)=M_{1+a}(h;v)`$, by induction. It no longer depends on U. Now average U in the g-factor, obtaining $`M_a(g;v)`$. Both limits are two-periodic in a, by induction. This proves the claim, one term at a time. No simultaneous choice of splitting axis for different terms is required.

Consequently, for each Z the bounded sequence $`d_a=E[Z M_a(f;v)]`$ satisfies

```math
(1+\mathcal S)^r(d_{a+2}-d_a)=0\qquad(a\ge1)
```

where $`\mathcal S`$ is the forward shift. The differences are $`(-1)^a`$ times a polynomial of degree at most $`r-1`$, by taking ordinary finite differences. Boundedness makes this polynomial constant, and summing on either parity makes the constant zero. Density of the tests gives the first line of (10).

**Removing the average.** Order the axes outside D and the support of v, let $`U_j`$ consist of the first j of them, and let $`\mathcal I_j`$ be the sigma field invariant, modulo null sets, under all finite permutations fixing D, the support of v and $`U_j`$ pointwise. These sigma fields are increasing. The variables

```math
B_j=M_1(f;v+U_j)
```

are $`\mathcal I_j`$-measurable and bounded in second norm. Moreover

```math
E[B_{j+2}\mid\mathcal I_j]
             = M_3(f;v+U_j)=M_1(f;v+U_j)=B_j.                     \tag{13}
```

For the first equality, test against any bounded invariant variable. Permuting the next two axes to any two fresh axes does not change that pairing. Average those choices together with the auxiliary third axis in (9); the three distinct fresh labels give exactly the pairing with $`M_3`$. That limit itself is invariant. The second equality is the already proved first line of (10), at the indicated fixed translate.

The even subsequence in (13) is a bounded-in-second-norm martingale. Its second-norm limit is already $`\mathcal I_0`$-measurable: every finite permutation outside the initial supports preserves each sufficiently long prefix **as a set**, so it preserves the corresponding B. Conditional expectation back down now gives $`B_{2j}=B_0`$ almost surely. We may put any given even-size U first. Applying this result also with one fresh axis already fixed in v shows the values for all odd-size U agree: for two distinct single axes compare both with their union together with a third fresh axis. Averaging the singleton therefore gives that common value $`M_2(f;v)`$. This proves the second line and completes the induction.

For generating functions $`\prod z_j^{X(C_j)}`$ of counts on fixed finite sets $`C_j`$, $`0<z_j<1`$, use the Taylor series in the counts with coefficients involving $`\log z_j`$. Convergence in second norm is uniform over all translates by the exponential bounds, so both lines of (10) apply. We may first use rational parameters and then continuity of the probability generating functions.

## 5. From empirical products to Poisson completion

First apply (10) to the count at zero. Put

```math
m=M_1 X_0,\qquad m'=M_2 X_0 .
```

These variables are invariant under all permutations, and $`M_1 X_v`$ is m on even words and $`m'`$ on odd words. The values of $`M_2 X_v`$ are interchanged: average $`M_1(X_0;v+e_i)`$ over a fresh i, using (9). Summing over any r-face, whose empirical mean under fresh translation is $`2^r\lambda`$, gives $`m+m'=2\lambda`$.

We record the elementary decomposition fact used here. If two independent nonnegative integer vectors have sum with independent Poisson coordinates, each vector itself has independent Poisson coordinates. Their joint probability generating functions are entire by domination by the sum, and their product is an exponential of an affine function. Thus each is zero-free. Restrict either function to any line $`z\mapsto z u`$ for fixed complex vector u. It has an entire logarithm whose real part on $`|z|=R`$ is bounded above by $`C_u(1+R)`$, by the generating function of the sum evaluated with all coordinates $`\max(1,R\max_j |u_j|)`$. Its mean is fixed by the central value, hence its mean absolute real part is also $`O_u(1+R)`$. The Fourier coefficient of positive order l of this real part is $`R^l/2`$ times the l-th Taylor coefficient of the logarithm. Let R tend to infinity to kill all orders at least two. Applying this on every line with the same logarithm near the origin gives an affine logarithm in all variables. Its linear coefficients are nonnegative by the degree-one probabilities, and normalization proves the fact.

We descend from dimension r to zero. For a fixed list of distinct parallel t-faces $`C_j`$, put

```math
f(X)=\prod_j z_j^{X(C_j)},\qquad X(C)=\sum_{v\in C}X_v,\quad 0<z_j<1 .
```

At $`t=r`$, both $`M_1 f,M_2 f`$ are deterministic generating functions of independent $`{\rm Poi}(2^r\lambda)`$ counts, by disjointness of the lists under distinct fresh shifts. This law holds also at the original position by hypothesis.

Suppose that the same assertion, for empirical laws $`M_1,M_2`$ and the original law, holds at dimension $`t+1`$. Take a fresh axis i. Then $`f(X) f(T_iX)`$ is the test in dimension $`t+1`$, since the larger faces are still distinct. Therefore

```math
(M_1 f)(M_2 f)=
             \exp\left(2^{t+1}\lambda\sum_j(z_j-1)\right) .         \tag{14}
```

To justify the left side, take $`M_1`$ of the product and average i in the pairing against bounded cylinder variables. By §3 we may first average i at the fixed auxiliary shift $`e_l`$ from $`M_1`$. Its factor becomes $`M_1(f;e_l)=M_2 f`$ by (10), independently of l. Averaging l gives (14). This is an identity of random variables, not just of expectations.

Both factors are probability generating functions by §3. Taking countably many parameters and applying the decomposition fact pointwise shows that each empirical law is a product Poisson law. For $`t\ge1`$ the means are deterministic $`2^t\lambda`$, since the two parities balance on each face. For $`t=0`$ the $`M_1`$ means are m on even sites and $`m'`$ on odd sites, and vice versa for $`M_2`$.

At the **original** position, average the expectation of $`f(X)f(T_iX)`$ over fresh i. This gives only

```math
E[f(X) M_1 f]=
                  \exp\left(2^{t+1}\lambda\sum_j(z_j-1)\right).      \tag{15}
```

For $`t\ge1`$ the deterministic factor yields the desired original law in dimension t, so the descent can continue. At $`t=0`$, (15) is exactly the generating-function assertion for the added Poisson counts. This proves Theorem 4. The difference between (14) and (15) is essential.

To finish Theorem 1, we identify m pathwise on the joint subsequential limit. For each fixed h, reading the first h unit differences after the random permutation amounts to sampling h numbers without replacement from the n in (6). The expected conditional sampling variance of their mean is at most $`C/h`$ by the uniform second moments in §2. Using (6) and passing to the limit gives

```math
E\left|h^{-1}\sum_{i=1}^h X_{e_i}-\lambda(1-H)\right|^2\le C/h .
```

One can use lower semicontinuity here. Thus $`m=\lambda(1-H)`$ by (8); (6) also gives $`H\in[0,1]`$. The conditional means in Theorem 4 are exactly those in (2). The generating-function identity gives all the asserted joint pairing consequences by taking equal parameters on each of the indicated pairs. This completes the proof. $`\square`$

## 6. Paying for a single collision

We now give a finite construction. Work with two base laws: U is the completely uniform table, and V uses independent uniform even columns. Both give identical uniform marginals on deleting a row. Under V, deletion preserves the **entire histogram of multiplicities** of full words, ignoring empty cells, since an even completion is unique. Under U, conditional on that projection, each bin is split by independent fair coins.

For any such histogram h let $`a(h)`$ be the chance of getting exactly one equal pair after these independent binary splits. Then

```math
0\le a(h)\le3/4 .                        \tag{16}
```

In fact a bin of size at least four gives at least two pairs. Two bins of size three do likewise. One bin of size three gives precisely one pair with probability $`3/4`$ and all other bins must avoid collisions. If there are only doubletons and singletons, with j doubletons, the probability is $`j/2^j`$.

Take the measure

```math
\tfrac43 {\bf1}_{X_0^{(n)}=1}\,U+
            \left(1-\tfrac43 a(h_{\rm full})\right)V ,             \tag{17}
```

where $`h_{\rm full}`$ denotes the full histogram. Both terms are nonnegative by (16). On deleting **any one row**, densities relative to the uniform subtable law are $`4a(h)/3`$ and $`1-4a(h)/3`$, with h the visible histogram. Thus the measure is a probability law and is admissible with no approximation. In particular it also works when more than one row may be omitted. The size-three bin in (16), however rare, is a reason not to use the doubleton calculation alone to choose the coefficient in (17).

Under U the first term has limiting mass $`w=\frac43\lambda e^{-\lambda}`$, all at count one. Under V the collision count is asymptotically $`{\rm Poi}(2\lambda)`$, and with probability tending to one all bins have size at most two, as in §2. Thus the generating function subtracted from that of V tends to

```math
\frac43 E\left[\frac{J}{2^J}z^J\right]
              =w z\,e^{\lambda(z-1)},\qquad J\sim{\rm Poi}(2\lambda).
```

This proves (5).

A mixed Poisson generating function extends to $`{\rm Re}\,z<1`$ as $`E\exp((z-1)\Lambda)`$ with $`\Lambda\ge0`$. It cannot become negative on the negative real axis. Formula (5), continued analytically, tends to minus infinity there. Moreover its probability of at least two, minus the corresponding probability for $`{\rm Poi}(\lambda)`$, is

```math
e^{-\lambda}\big[1-\lambda/3-(1+2\lambda/3)e^{-\lambda}\big] .
```

This is negative for $`\lambda\ge3`$. The upper benchmark $`{\rm Poi}(2\lambda)`$ has a still larger probability, proving Theorem 3. $`\square`$

One can replace the first weight in (17) by any nonnegative function of the full histogram whose expected value after binary splitting is at most one **for every histogram**. Use one minus this conditional mean for the second weight. The same proof gives an exact law. The completion identity is a necessary restriction on all limiting laws, not a claim that this particular construction exhausts them.
