# Birthday laws at prescribed differences

## One hidden row, arbitrary moving targets

*内部候选证明，使用[生日补全律][B]与[单隐行反演][I]。未经过外部同行评议或形式化验证。*

把两列完全相同算一次生日碰撞。现在也可以事先指定几种差值，比如只差第一位、恰好每一位都相反，或任意随表长变化的掩码。每种差值都记录撞到的是哪两列。即使有的差值恰好是另外两个的和，删去任一行都严格均匀的表，在生日尺度上也只给出一条联合限制：**补上适量的条件泊松噪声，所有图恰好变成独立的同强度泊松图。** 噪声只看一个公共的奇偶偏置，目标只需知道奇偶性。

最难的是同时实现奇、偶目标。把所有列都变成偶校验的旧办法会抹掉奇目标。我们保留一张稀疏子表，使其整张表的分布在所有偏置下都相同，再用解析延拓比较不同的稀化率。

## 1. The joint law

Let $`N=2^n,\ \binom b2/N\to\lambda\in(0,\infty)`$. The columns of a binary table are $`Y_i\in\mathbb F_2^n,\ 1\le i\le b`$. Require that deleting **any one** of the n rows makes the entire remaining table exactly uniform. Put

```math
\sigma(v)=(-1)^{|v|},\qquad
 h_n=\frac1b\sum_i\sigma(Y_i)\delta_{i/b},\quad
 \Lambda=2\lambda\,dx\,dy\big|_{\mathcal D},\qquad
 \mathcal D=\{0\le x\le y\le1\}.
```

Let $`v_{j,n}`$ be any finite list of deterministic words, eventually distinct, with eventually fixed signs $`\sigma_j=\sigma(v_{j,n})`$. For $`u\in G=\bigoplus_{i\ge1}\mathbb F_2`$ define

```math
X_{j,u,n}=\sum_{\substack{i<l\\ Y_i+Y_l=v_{j,n}+\pi_n u}}\delta_{(i/b,l/b)},
                                                               \tag{1}
```

where $`\pi_n`$ uses the **same** independent uniform permutation of the row indices for every j and u, taking the first n bits of u. In particular the centers $`X_{j,0,n}`$ use no permutation at all. Use joint weak convergence on finite lists with the weak topology on finite measures. Write $`\Pi_\nu`$ for a Poisson point process of intensity $`\nu`$.

**Theorem 1.** The exact set of limits is given by the following prescription.

* Take a random signed measure $`h(x)\,dx,\ |h|\le1`$ almost everywhere, and random finite point measures $`X_{j,0}`$ on $`\mathcal D`$. The only constraint on their joint law is

```math
\left(X_{j,0}+\Pi_{(1-\sigma_j h(x)h(y))\Lambda}\right)_j
             \ \stackrel{\rm law}=\ \bigotimes_j {\rm Law}(\Pi_{2\Lambda}).
                                                               \tag{2}
```

Here and below an equality to a product of laws means equality of the joint law. On the left draw the noises independently **conditional on all the given data**.
* Given these data the remaining $`X_{j,u}`$, for all $`u\ne0`$, are conditionally independent with laws

```math
\Pi_{(1+\sigma_j\sigma(u)h(x)h(y))\Lambda}.    \tag{3}
```

The result holds also for countably many prescribed sequences of targets under the same eventual conditions on every finite list. For example with just two centers, 0 and the first unit word, one may have $`h=1`$ or $`-1`$ at random, the odd center empty and the even one an unconditionally Poisson process with **any dependence** on the sign of h. The two processes in (2) are not asserted independent of h. The first unit word in random order, on the other hand, is governed by (3) for the center 0.

The proof of sufficiency will not attempt to lift every finite-dimensional mixture **before** passing to the limit. We first make all colors possible and then implement a truncated mixture by domination, leaving nonnegative mass to fill the exact marginal constraints.

## 2. Necessity and a finite version

Use any fixed dyadic interval partition of the column positions into types $`i`$ of positive lengths $`d_i`$, with any consistent endpoint convention. Write $`e=(j,i,l),\ i\le l`$, labeling a target and an unordered pair of types. Put

```math
\lambda_e=(2-{\bf1}_{i=l})d_i d_l\lambda,\qquad m_e=2\lambda_e .
```

Write $`X_u^e`$ for a corresponding limit count. For any fixed u and e the counts have bounded moments of each fixed order by projection away from a single axis. Expected counts in a region are bounded by $`2/N`$ times the number of candidate pairs. These observations give tightness on the compact triangle, and imply that limiting points avoid dyadic boundaries and the diagonal by shrinking open strips. Also any limit of $`h_n`$ has the indicated form by domination of the variation by the uniform grid measure.

In each finite list, sums on distinct parallel two-site faces, indexed also by target and type, have independent Poisson limits of means $`m_e`$, with moment convergence. Indeed after deleting the common face axis these are counts at specified projected differences. Distinct targets have distinct projected differences in this list with probability tending to one. A coincidence would require a fixed nonzero word to be the random permutation of one of finitely many bounded-weight words, including possible flips of the face coordinate. Condition on the permutation and use [B, §2]: disjoint pairs give the stated means, and components of three or more vertices are negligible uniformly in the prescribed differences. Even on a coincidence the fixed moments are bounded. These statements are about joint laws, not conditional on $`h_n`$.

The counts at fresh axes also satisfy

```math
\frac1n\sum_{a=1}^n X_{e_a,n}^{e}
   =\lambda_e(1-\sigma_j h_{i,n}h_{l,n})+o_{L^2}(1),                \tag{4}
```

where $`e_a`$ is a coordinate word and $`h_{i,n}`$ is the average column sign within type i. To see this first use all columns in one type, denoting their number by b for this calculation. For the character $`\chi_w`$ put

```math
U_w=\frac{(\sum_i\chi_w(Y_i))^2-b}{b(b-1)},\qquad r_w=1-2|w|/n .
```

The average count divided by $`\binom b2/N`$ is precisely
$`\sum_w r_w\chi_w(v_{j,n})U_w`$. Subtracting the diagonal **before** the transform matters when the target itself has weight one. The visible nonconstant part tends to zero in second norm by [B, (7)]: for any covered family the $`U_w`$ are centered orthogonal with variance $`2/(b(b-1))`$, and the extra character factors have modulus one. The constant and all-ones characters give (4). Applying this also to the union of two types and subtracting both single-type formulas proves the general case.

Here are details on applying [B, §§3–5]. The limiting field has the simultaneous axis-permutation invariance, without assuming translation invariance. Attach a separate index e to each factor of each monomial in the fresh-axis empirical averages there. The product of face sums along a fixed coordinate has independent copies over fresh shifts, as just proved; splitting at that coordinate leaves the indices unchanged. Thus the moment induction and the invariant martingale of [B, (11)–(13)] apply with these indices. In the generating-function step, for a test $`F=\prod_{u,e}z_{u,e}^{X_u^e}`$ on finitely many distinct site-index pairs with $`0<z_{u,e}<1`$, parallel merging along a fresh axis preserves distinctness of the indexed faces. The product law in [B, (14)] uses means $`m_e`$; its vector Poisson factorization applies to the whole list. The empirical means at the first fresh shift of zero are (4), by sampling without replacement as in [B, §5]. Hence the second-norm empirical average $`M_1 F`$ over one fresh shift satisfies

```math
\begin{split}
 M_1 F&=\exp\left(\sum_{u,e}\lambda_e
       (1-\sigma_j\sigma(u) h_i h_l)(z_{u,e}-1)\right),\\
 E[F M_1 F]&=\exp\left(\sum_{u,e}m_e(z_{u,e}-1)\right),
 \end{split}                                                       \tag{5}
```

by [B, (14)–(15)], where $`h_i`$ is the interval mean of h. For $`u=0`$ this gives (2) in counts. For a given axis a and F using only sites not involving it, the conditional generating function of the shifted test is $`M_1 F`$ given h and all sites not involving a: test first against bounded functions of h and a finite such list and average a over fresh axes by invariance. Remove all sites involving one axis at a time to obtain (3). Refining the partitions proves the assertions for measures.

For sufficiency fix the partition. Along a subsequence we may and do suppose that the span of the targets has been identified with a fixed finite binary vector space V: write $`\iota_n:V\to\mathbb F_2^n`$ for the injections. The named targets have fixed indices in V, and all signs on V are fixed. By further extraction assume the weights of the images of each vector are eventually constant or tend to infinity. Write $`V_0\le V`$ for the vectors of bounded weight. We will construct the law for **all** targets in V. For any not originally requested in this finite problem, adjoin conditionally independent centers with the intensities $`(1+\sigma_j h(x)h(y))\Lambda`$ given h and the requested centers. This preserves (2), since even given all previous data the newly completed law is constant. From now on let e run over all resulting target-type pairs.

Put $`a_i=(1+h_i)/2`$, and write $`a_{i,+}=a_i,\ a_{i,-}=1-a_i`$. A sign is also called a color. Set

```math
p_e(a)=\sum_{s=\pm1}a_{i,s}a_{l,\sigma_j s}
                =\frac{1+\sigma_j(2a_i-1)(2a_l-1)}2.
```

With X the vector of center counts, (2) becomes the following identity of joint laws:

```math
X+{\rm Poi}(m(1-p(a)))\ \stackrel{\rm law}=\ {\rm Poi}(m).    \tag{6}
```

Here products of vectors are coordinatewise and a Poisson vector has independent coordinates, drawn conditionally on the left.

We may assume a belongs to a compact box
$`\mathcal A=[\epsilon,1-\epsilon]^{\#\mathrm{types}}`$ with $`0<\epsilon<1/2`$. Indeed scale h by $`\sqrt t`$, $`0<t<1`$, retain each point of X independently with probability t and add independent Poisson vectors of means $`m(1-t)/2`$. This changes p to $`t p+(1-t)/2`$, and (6) is preserved by thinning the completed vector and adding independent noise of means $`m(1-t)`$. Let t tend to one at the end.

Write $`U_a`$ for independent columns with mass $`2a_{i,s}/N`$ at each word of color s and type i. Under this law the vector $`X_n`$ of center counts tends to $`{\rm Poi}(mp(a))`$, and the type-average signs converge to $`2a_i-1`$. The factorial moment calculation above works verbatim with the atom bound $`2/N`$ and the disjoint-pair probabilities $`2p_e(a)/N`$.

The remainder of the proof realizes (6) at fixed partition and fixed compact box. The span V need have no relation to a coordinate subspace.

## 3. A common thinning suffices

Let $`A_n\ge0`$ be a function of the entire table of mean one under the fully uniform law, and a sum of real functions each omitting one whole row. The summands need not be nonnegative. These are the dual witnesses of [I, §2]: a prescribed submeasure can be extended to an admissible probability measure if and only if its integral against every such witness is at most one. Indeed finite-dimensional cone separation applied to the vector of residual marginals gives just these tests. A nonzero separating pullback can be normalized by its strictly positive uniform integral. Put

```math
\nu_a=A_n U_a .
```

This is still a probability law: in each summand and at fixed other rows the omitted row parametrizes the entire color vector bijectively. Thus under the uniform law weighted by $`A_n`$ the colors are independent fair signs, and under $`\nu_a`$ their probabilities are $`a_{i,s}`$.

Fix $`0<\delta<\epsilon/2`$ and write $`c=2\delta^2`$. For a subprobability measure F on finite count vectors let $`{\rm Thin}_q F`$ be its pushforward by independent binomial retention with rates $`q_e`$. We also write F for its probability generating function, not necessarily normalized.

**Lemma 2 (compatible thinning).** There are functions $`0\le D_{a,n}\le1`$ of the table, measurable also in a, independent of the witnesses, with

```math
\inf_{a\in\mathcal A}E_{U_a}D_{a,n}\to1.
```

For every sequence of witnesses one can pass to a subsequence on which there are subprobability measures $`F_a`$ on count vectors, continuous in a coordinate by coordinate, satisfying

```math
\begin{aligned}
  &\sup_{a\in\mathcal A}\left(E_{\nu_a} D_{a,n}{\bf1}_{X_n=k}
                                        -F_a(k)\right)_+\to0
                                  &&\text{for each fixed }k,\\
  &{\rm Thin}_{c/p(a)} F_a \quad\text{is independent of }a .
 \end{aligned}                                                     \tag{7}
```

Here $`F_a(k)`$ denotes a point mass, not a generating function evaluation.

The proof occupies §§4–6. Note that we do **not** require a common count law from which all the $`F_a`$ arise by positive thinning with rates $`p(a)`$. Such a stronger demand would go in the wrong direction: all-even tables give no pairs of odd parity.

To see that the lemma suffices, write $`\mu_k(da)`$ for the joint law of a and $`X=k`$ in (6). Define positive finite measures

```math
g_k(da)=\frac{\mu_k(da)}{{\rm Poi}(mp(a))\{k\}}.
```

Dividing (6) at every vector l by the probability of $`{\rm Poi}(m)`$ there gives

```math
\sum_{k\le l}\int {\Pr}\{ {\rm Bin}(l,p(a))=k\}\,g_k(da)=1. \tag{8}
```

The masses of $`g_k`$ grow at most polynomially in $`|k|=\sum k_e`$. Indeed sum (8) over $`0\le l_e\le C(k_e+1)`$, where C is a fixed large constant using the positive lower bound on p. For each a one may take $`l_e=\lfloor k_e/p_e(a)\rfloor`$. The coordinate k is then a mode in each binomial and has probability at least $`1/(l_e+1)`$ there. Both the reciprocal of the resulting product bound and the number of summed identities are polynomial in $`1+|k|`$.

**Lemma 3 (analytic test).** Every family as in the second line of (7), continuous as there, satisfies

```math
\sum_k\int F_a(k)\,g_k(da)\le1 .      \tag{9}
```

**Proof.** For a vector q with positive entries let
$`\mathcal D_q=\prod_e\{z:|z-(1-q_e)|<q_e\}`$.
On $`\mathcal D_{p(a)}`$ prescribe the holomorphic function

```math
F(w)=F_a\left(1+\frac{w-1}{p(a)}\right).
```

By (7) all these prescriptions agree on $`\mathcal D_c`$, using the constant vector for c. They agree on the entire overlaps by convexity and analytic continuation. Here $`0<c<\min p_e(a)`$. Write $`v=1-c`$, and for real $`0\le t<1`$ put

```math
F_t(w)=F(v+t(w-v)),\qquad
 F_t(1-p(a)+p(a)z)=F_a\big(tz+(1-t)(1-c/p(a))\big).              \tag{10}
```

The latter function of z has nonnegative Taylor coefficients. For t in a compact subinterval of $`[0,1)`$ and in a small complex neighborhood thereof it is bounded by one for $`|z_e|\le1+\eta`$ with a common $`\eta>0`$; this follows from the right side and the uniform strict interior margin. Thus Cauchy's bound and the polynomial mass estimate show that

```math
\sum_k\int [z^k]F_t(1-p(a)+p(a)z)\,g_k(da)
```

is analytic locally along this interval. The Taylor coefficient of order j in t at zero of $`F_t(w)`$ is a polynomial in w. Applying (8) to each monomial shows that the corresponding coefficient of the sum is that polynomial evaluated at $`w=1`$. Hence the sum is $`F_t(1)`$ by continuation. This is at most one by (10). For each k the coefficients in z tend to $`F_a(k)`$ as $`t\uparrow1`$, for example by uniform convergence on smaller polydisks. Fatou's lemma proves (9). $`\square`$

At a fixed cutoff J prescribe the nonnegative measure

```math
\omega_n=\sum_{|k|\le J}\int D_{a,n}{\bf1}_{X_n=k}\, U_a\,g_k(da).
                                                                  \tag{11}
```

Its integrals against the witnesses are at most $`1+o(1)`$ uniformly, by (7) and (9) on a subsequence of any proposed violating sequence. After division by such a common bound at least one it can therefore be extended to an admissible law. By the independent limits in §2, bounded convergence and the cutoff property of D, its controlled part tends in counts and type-average signs to the requested mixture through $`|k|\le J`$. Letting J grow gives the desired approximation. The argument uses the full identities (8), even though only finite truncations have to be packed.

## 4. Coupling by deleting columns

Draw the table Y under $`\nu_a`$. Retain each label of type i and color s independently given Y with probability

```math
\delta/a_{i,s}.
```

Write Z for the retained subtable, including the names of its labels. Its law is **exactly independent of a**. In fact, for a fixed summand of $`A_n`$, hold all other rows fixed. In the omitted row the choices for a retained label have weights $`\delta,\delta`$, and the summed-out weight for each unretained label is $`1-2\delta`$. This proves the assertion by linearity.

We need a cutoff on Z which lets us read certain local identities on Y. Work with the pseudometric

```math
d_V(x,y)=\min_{v\in V}|x+y+\iota_n v|.
```

Also record whenever $`x+y=\iota_n v`$, including the exact value of v. We call such an unordered pair of labels an edge, even for $`v=0`$. A component at distance zero is a clique. Set

```math
J_n=\lfloor n^{1/5}\rfloor,\quad F=\lfloor n^{7/10}\rfloor,
       \quad L=\lfloor n^{4/5}\rfloor .
```

In this section F is a distance cutoff. For any subtable let P be the maximum number of disjoint pairs at distance at most $`J_n`$, and R the maximum number of disjoint triples of diameter at most L. For a function $`\chi_0`$ equal to one up to one, linear from one to zero between one and two and zero thereafter put

```math
\gamma(Z)=\Gamma(Z)\chi_0(P(Z)/e^{\sqrt n}),\qquad
 D_{a,n}(Y)={\bf1}_{R(Y)=0}\, E[\gamma(Z)\mid Y].                 \tag{12}
```

The expectation here uses just the retention probabilities, with no witness.

We specify $`\Gamma`$ and the features of [I, §§3–4] we use. For arity $`m\ge3`$ choose offsets $`w_i\in V,\ w_1=0`$ in the ordered tuple T of m labels. Translate the words separately by $`\iota_n w_i`$. Let $`\Delta_j\in\mathbb F_2^{m-1}`$ be the j-th row of these words relative to the first bit in that row and d the number of nonzero $`\Delta_j`$. Use

```math
K_w(Y_T)=\prod_{j=1}^n r(\Delta_j),\qquad r(0)=1,\quad
   \sum r=0,\quad r(x)\text{ near }-1/(2^{m-1}-1)\quad(x\ne0).
```

The neighborhood is the one in [I, (7)], in particular $`|r(x)|\le1/2`$ off zero. Use a countable dense list, all slot permutations, all offsets, and restrictions to any prescribed ordered label types or colors (including simultaneous restrictions). With the far kernels $`K_w{\bf1}_{d>F}`$, use the section cutoff (11) of [I]. Its table argument is Z, not Y. It has the following properties:

1. $`0\le\Gamma\le1`$. Changing or deleting any bounded number of labels changes it by $`o(1)`$, uniformly on all tables, including subtables. Under any independent columns uniform within their specified parity classes it is one with probability tending to one, uniformly over the classes and subsets of labels.
2. For each fixed listed kernel, a sum of its far part over ordered injective tuples in Z with weight $`\Gamma(Z\setminus T)`$ is $`o(1)`$, uniformly in Z. One may first prescribe some slots and their labels and require all others to avoid a common exceptional set of size $`\exp(O_m(\sqrt n))`$. The assertion remains true for the sum of $`\exp(O_m(\sqrt n))`$ such quantities with bounded coefficients.

Here are details verifying these uses with the extra restrictions. In [I, §3] include the variants with offsets and type indicators in the section vectors for $`0\le j\le m`$ external slots. Arbitrary external words are allowed, so translations there just change the chosen words. In the small-section estimate the random partition among the slots can be intersected with the specified type classes and the available labels. Within a slot the offset maps a parity class to a parity class. The Fourier estimates in [I, (9)] are uniform in all such classes; the label-reuse expansion in [I, (10)] uses only the upper bound b for each disjoint list. Thus the failure probability for each fixed kernel is uniformly small, for **any fixed** availability and color assignment. No union over deterministic subsets of labels is needed.

For a fixed finite list the number of section scores in [I, (11)] is still $`\exp(O(n))`$. A forced slot carries its type and offsets. In bounding it by a higher external section we exclude reuse of its label in later slots by finite inclusion-exclusion, fixing further slots. Thus the bounds on restoration and mixed deletion differences [I, (12)–(13)] are unchanged up to constants. In particular section norms $`e^{-\tau F}`$ for fixed positive $`\tau`$ still absorb the exceptional-label factors in property 2 by the last argument of [I, §4]. Use the slow diagonal there to include the countable list. These checks require no invariance of $`\Gamma`$ under translations of a color class.

The independent law $`U_a`$ gives $`R(Y)=0,\ P(Y)\le e^{\sqrt n}`$ with probability tending to one uniformly: balls of radius L have size at most $`|V|N^{o(1)}`$, so use $`O(b^3N^{-2+o(1)})`$ for triples and $`O(b^2 |V|(2n)^{J_n+1}/N)`$ for the expected number of close pairs. Conditional on retention and colors the retained slots are still independent and uniform within classes under $`U_a`$. Property 1 proves the first assertion of Lemma 2.

Here are the tests on Y. For an ordered tuple T of prescribed types let $`O=Y\setminus T`$. Take a fixed integer $`l\ge1`$, and any bounded test $`h_l(O)`$ of the graph of distances at most l, recording colors, types, distances and exact edge values, ignoring isolated vertices and invariant under relabeling within types. Write $`B_l(T,O)`$ for the indicator that no outside word is within distance l of the **first** tuple word. All distances for these tests use $`d_V`$. For fixed integer C put

```math
H(O)={\bf1}_{R(O)\le C}\chi_0(P(O)/e^{2\sqrt n})\, h_l(O),
 \qquad B_T={\bf1}_{T\subseteq Z}/(2\delta)^m .
```

Then with $`s_i`$ denoting colors, for any bounded function f of a single color,

```math
E\sum_T B_T\gamma(Z\setminus T) H(O) B_l(T,O) f(s_{T_1})
                     K_w(Y_T){\bf1}_{d\le F}=o(1).               \tag{13}
```

There is also a test for each $`m\ge2`$, without any distance cutoff in the kernel:

```math
E\sum_T B_T\gamma(Z\setminus T) H(O)\ s_{T_1}\,
     {\bf1}_{Y_{T_i}+\iota_n w_i\ {\rm all\ equal}}=0.             \tag{14}
```

Expectations use $`\nu_a`$ and retention. In (13) without the restriction on d and in (14), integration over the retention of the tuple replaces $`B_T`$ by $`\prod_{i\in T}(2a_{\mathrm{type}(i),s_i})^{-1}`$, undoing the tilt on the tuple. Everything outside is independent of those retention decisions given Y. For each summand omitting one row, sum first over the tuple bits there. In (13) one can keep its anchor bit fixed and use $`\sum r=0`$, even with offsets. In (14) the two assignments consistent with equality cancel by the anchor sign. This proves both zero identities before truncation.

For the truncation in (13) only $`T\subseteq Z`$ is used. If any term is nonzero, $`R(Y)\le C+m,\ P(Y)\le 2e^{2\sqrt n}+m`$. At most $`\exp(O_{m,C}(\sqrt n))`$ labels of Y lie on a pair of distance at most l, since a maximal matching covers each such pair by one endpoint and each ball of radius l has at most $`3(C+m)+2`$ labels. By [I, §5] an exceptional list of the same order determines how deleting any m labels changes $`R(Y),P(Y)`$ and $`P(Z)`$: include a maximizing packing for each statistic, branch on deletion of one of its labels and repeat to depth m. Include all the above close-pair labels too. After specifying the slots using exceptional labels and fixing them, all factors of the far sum apart from its kernel and $`\Gamma(Z\setminus T)`$ are constant on the permitted tuples. Indeed $`B_l`$ is one for a nonexceptional anchor, and $`f`$ there may require specifying the first color. For this last purpose use the included slot color restrictions of [I, §3]; these preserve both properties by conditioning on colors. Property 2 now gives (13).

## 5. What can be read inside a finite cluster

Fix a witness sequence and any sequence of biases $`a_n\to a`$ in the compact box. In this section use $`a_n`$ in the finite laws. Work with the joint laws of Y and Z weighted by $`\gamma(Z)`$, of mass at most one. We give the limiting procedure precisely; no bound on the total size of the density $`A_n`$ pointwise is assumed.

On each fixed finite R stratum of Y the labels in triples of diameter at most $`n^{3/4}`$ number only $`O((R+1)^2)`$. Indeed a maximal matching of such triples covers each of them by one label, and each covering ball contains at most $`3R+2`$ labels. Record these labels in random order with types, colors, retention indicators, their mutual distances (including after each translation of one word by an element of V), and, for each ordered subtuple and choice of offsets, the counts of each nonzero row pattern after translation. Include R after any subset of these deletions. Also record the total counts of edges by value, types and colors in both tables, allowing infinity in the limit. One can include the analogous finite records on Z. Also include all counts of the corresponding exterior pair colors after deleting any subset of this bounded list. Use compact extended integers with infinity as limit point, passing to subsequences for every finite R stratum and for every fixed total count vector there. Equivalently keep the stratum weights and compact conditional records, ignoring strata of vanishing weight. These records allow a further realization with almost sure convergence when useful.

Use the **sum** over finite limiting R and over finite limiting total edge counts, not the conditional laws given these values. The resulting subprobability on the Y data will be called the retained law; retention of labels is separately indicated. The same finite-stratum restriction on Z gives precisely its Z marginal. Indeed $`R(Z)\le R(Y)`$, and given Y, Z sees at least the retained triples of a maximizing matching, stochastically at least $`{\rm Bin}(R(Y),\delta^3)`$. A diverging total edge count also forces a diverging disjoint edge matching since distance-zero classes are cliques, and we have the corresponding bound with $`\delta^2`$. For fixed upper cutoffs on Z these estimates make all tails in the Y strata negligible even under weighting by at most one. Then increase the Z cutoffs. Likewise,

```math
E[\gamma(Z){\bf1}_{P(Y)\ge e^{2\sqrt n}-O(1)}]=o(1)          \tag{15}
```

by the pair matching bound with $`\delta^2`$. Consequently the P cutoff of the **outside table** in the tests can disappear in the limit once the numbers of contributing tuples are bounded.

Finite distance in the recorded limit is an equivalence relation. The classes of size at least three are called clusters. All groups of at least three labels at bounded mutual distances are captured, and no label outside such a class can be at bounded distance from one of its members. Record for each cluster its size, ordered types, colors and decorations: each internal pair is labeled with its exact difference in V if one exists and otherwise left blank. The edges outside clusters are disjoint; keep their counts by value, types and colors. Call these exterior edges. For definiteness orient types in increasing order, using independent fair order for equal types. Lists of clusters of like sizes and the labels inside a cluster can likewise be uniformly ordered. These orderings specify only exchangeable versions, not a conditioning on the actual column indices.

On these records Z is given by retaining the labels independently with the prescribed color probabilities $`\delta/a_{i,s}`$, restricting decorations and forgetting the parts no longer observed. In particular a cluster restriction of size two contributes an exterior edge exactly when its decoration is not blank. To justify conditional independence under weighting, cut off R and the total edge counts first. The selected list of labels in all the recorded triples and edges is then of bounded length and chosen from Y without using retention. Removing these labels from the argument of $`\gamma`$ costs $`o(1)`$ uniformly by property 1 and the Lipschitz cutoff on P. With this change their retention decisions are independent of the weight given Y. This proves the assertion by passage to the limit, then exhaustion. Any Z cluster is a restriction of a Y cluster. More formally one may first read components of size at least three in the graph at distance cutoff l, then let l increase in the limit. At fixed l any vertex of such a component belongs to a triple of diameter at most $`2l`$, even if the component is a long path. Thus these readings and the adjusted exterior counts are determined by the records. For every fixed finite stratum the readings stabilize as l increases.

We need the following law on Y. Colors of the individual cluster labels will be important, but we do **not** claim a single common latent decoration sampled before all colors.

**Lemma 4.** Under the retained law, conditional on the ordered cluster types (including sizes) and the exterior count vector by e, the following hold:

1. Cluster colors are independent with the probabilities $`a_{i,s}`$. The conditional joint distribution of the decorations restricted to any specified subsets of the clusters depends only on the colors in those subsets.
2. The orientations of the exterior edge colors are independent of the cluster colors and decorations and of one another. For an exterior edge of index $`e=(j,i,l)`$ the two colors are $`s,\sigma_j s`$ with probability

```math
a_{i,s}a_{l,\sigma_j s}/p_e(a).              \tag{16}
```

**Proof.** Work first with an ordered cluster of size m, fixing its types and testing the other clusters and the exterior data including their colors at finite values. As in [I, §6] one may sum over choices of the designated cluster and work with this finite measure. Ordered tests on other data are averaged over their orderings. Divide the measure for each color pattern on the designated cluster by the product of its color probabilities, and denote the resulting measure on decorations by $`P_s`$, where s is now a pattern. For a partition of the m labels impose consistent exact offsets in V **within each block**, measured from its representative, with no constraints across blocks. We show:

```math
\begin{gathered}
 P_s\{\text{all imposed offsets occur}\}
        \text{ is constant over all compatible patterns }s .
 \end{gathered}                                                      \tag{17}
```

Incompatible patterns are those violating the signs of the imposed offsets and have zero weight in this event.

First take at least two blocks. Apply (13) with $`h_l`$ fixing the other data by the component readings just described. At fixed C the contributing near tuples are bounded in number: $`R(Y)\le C+m`$, and $`d\le F`$ forces boundedly many candidate labels by the triple packing bound, since all their mutual $`d_V`$ distances are at most F. We may replace $`\gamma(Z\setminus T)`$ by $`\gamma(Z)`$ uniformly here. We may then integrate out the retention on T, replacing $`B_T`$ by the product of inverse doubled color probabilities, with an $`o(1)`$ error. For this assertion one can equally first integrate out that retention against the original deletion weight and then restore T in the cutoff. Use (15) to remove the outside P cutoff. At fixed C and l pass to the limit. Diverging translated distances have zero contribution since $`|K_w|\le 2^{-d}`$. Bounded translated distances give the limiting product of the row values r by the recorded row counts. Total edge counts are necessarily bounded for a contribution to the fixed outside data: bounded R bounds clique sizes, and deleting m labels removes only boundedly many edges.

Now let l increase. The isolation test forces T to be a whole cluster since a bounded-distance outside label would violate it. Then increase C, removing the R test and keeping all finite strata. Indeed the number of choices at this last step is bounded independently of C by the fixed list of other clusters. Contributions on $`C<R(Y)\le C+m`$ therefore disappear. This order of the limits avoids requiring uniform integrability of cluster counts over the original witnesses.

For the given offsets the resulting identity holds for a dense list of row functions in the neighborhood used for the cutoff. The identity is now an integral of a monomial in the nonzero-pattern values of r, with the bounded anchor test f, under a finite measure after dividing out the color probabilities. Extend it on the affine subspace $`r(0)=1,\ \sum r=0`$ to all real such functions with $`|r(x)|\le1`$. Indeed for strict bounds off zero the series is analytic by geometric bounds on each compact subregion, so continue from the neighborhood there by convexity. Use bounded convergence at the boundary. Only the tuples with bounded translated distances are used in the extended identity.

Here we take care with offsets that may themselves have diverging weights. Choose an anchor block and let its representative be first. For each block translate by the imposed offsets so that its required representative agrees with all its members when the requirement holds. In addition, translate all members of each non-anchor block by the same vector, chosen separately from a fixed transversal of $`V/V_0`$. For every cluster satisfying the requirement **exactly one** list of these additional translations makes all translated distances finite: for each representative the vectors bringing it to finite distance from the anchor are a coset of $`V_0`$. This follows from the recorded distances, finiteness of V and the triangle inequality.

To test any nonempty collection of block signs, take an anchor so at least one tested block is not the anchor block. As row function impose bit equality within the translated blocks, and on this event take the character of the selected representative bits relative to the first bit. This has sum zero over the row differences because of a free non-anchor bit, and value one at zero. The row product is the required product of the original representative signs times deterministic translation signs and a possible power of the anchor sign. Cancel the latter by f and the former by constant factors. Sum the resulting zero identities over the transversal choices. By the preceding uniqueness we have tested the imposed event once, without any residual distance restriction. Thus all nonconstant Fourier coefficients in the free block signs vanish, proving (17) whenever there are at least two blocks.

For one block of size $`m\ge3`$ use (14) on the same outside tests. The limiting steps have the same bounds, but there is no isolation. A selected tuple that is a proper subset of a larger cluster has vanishing total contribution. Indeed the remaining labels of that cluster either number at most two or constitute a specified outside cluster, so the size and number of choices are bounded even at the last exhaustion in C. Express the required decoration of the remaining labels by inclusion-exclusion on exact offsets **among those remaining labels only**. Every resulting requirement, including the selected block, has at least two blocks; inconsistent offsets contribute zero. For each choice of the remaining colors, (17) already proved makes the two anchor-color contributions cancel after dividing out the selected color weights. The outside test never imposes additional links to the selected block. Thus the whole-cluster terms give (17) also for one block.

For $`m=2`$ the same test (14) gives (16). More explicitly fix the other data in the outside test. At fixed C the number of contributing pairs is bounded: the graph contains only a bounded number of edges after deleting them and clique sizes are bounded by R. This again permits the preceding cutoff replacements. Proper subsets of clusters cancel just as above, including the case of a single leftover label. Exterior pairs of given type and value remain, with color probabilities divided out and the first color used as sign. Hence the two orientations have equal rescaled mass. To apply this statement when several exterior edges have the same index, one may order them uniformly. Testing the remaining list and summing over the choice of the distinguished edge is precisely testing a specified place in this ordering up to a fixed multiplicity. For identical endpoint types average also over the two orders within the pair. This proves conditional independence and (16).

Finally for the partition into singletons (17) gives the product color law, even on testing the other clusters. To restrict decorations to subsets, expand each requested event by inclusion-exclusion over exact differences among the retained labels alone. Unretained labels are singleton blocks and do not affect compatibility. Apply (17) to each cluster in turn, with all other colors and decorations fixed, and then sum out unused decorations. This proves the claimed independence from the unretained colors. $`\square`$

## 6. Removing every large cluster at once

Before taking any bias sequence, pass to a subsequence on which the weighted Z records on all finite strata of R and finite total edge count converge. This choice does not involve a. It is possible by the compact records in §5 applied to Z alone and the exact common law in §4. For any subsequent choice $`a_n\to a`$ take further limits on Y as in §5. The marginal on the corresponding Z data agrees with the one already chosen. In particular the common Z law here means a single subprobability, including its mass, **not** merely a law after renormalization.

For such a Y limit let $`F_a`$ be the measure of its exterior count vector on the event that the list of clusters is empty. By (16) each exterior edge survives in Z independently with probability

```math
\sum_{s=\pm1}\frac{a_{i,s}a_{l,\sigma_j s}}{p_e(a)}
             \frac{\delta}{a_{i,s}}\frac{\delta}{a_{l,\sigma_j s}}
                =\frac{c}{p_e(a)} .                               \tag{18}
```

If the Y clusters could be recognized from Z we could restrict to their absence immediately. Instead we use a second thinning.

Fix $`0<z_e<1`$. Test the Z data by a factor $`z_e`$ on each exterior edge and the following test independently on each Z cluster. For real t just below $`2\delta`$, retain each cluster label anew independently with probability $`t/(2\delta)`$. Use a zero factor if at least three remain, the factor

```math
z'_e(t)=1-(2\delta/t)^2(1-z_e)                \tag{19}
```

for two forming an edge of index e, and one otherwise. Average this test over the new randomization. For t sufficiently close, all these factors are in $`[0,1]`$. Applied to an existing size-two restriction of a Y cluster, this procedure would leave the expected factor exactly $`z_e`$ for an edge and one otherwise. Thus we can pretend the second thinning is applied within **all** Y clusters, regardless of which size restrictions were observed in Z. Exterior edges of Y are treated just by (18).

Given the cluster sizes, ordered types and exterior counts on Y, the resulting expectation has a particularly simple form. Call these data H. If $`I`$ is a set of cluster labels containing at most two of each cluster, let $`D_I(t)`$ be the following expected product. Give the labels in I independent fair colors. Draw the decorations on I from their conditional joint law in Lemma 4, which requires no other colors. Take the product of (19) on exact edges of the size-two restrictions, with other factors one. Then the total expected test is the integral over H of

```math
\prod_e (1+(c/p_e(a))(z_e-1))^{r_e}
  \sum_I t^{|I|}(1-t)^{D-|I|}D_I(t),                               \tag{20}
```

where $`r_e`$ are the exterior counts on Y and D is the total number of its cluster labels. Indeed the two thinnings retain a label of color s and type i with probability $`t/(2a_{i,s})`$. After averaging over colors this is t and a surviving label has fair color. The non-survivors can be summed out without changing the needed decorations by Lemma 4. This argument does not presume independence of decorations of different clusters.

For each fixed z the integral (20) is analytic along the real segment $`[2\delta,1]`$, including a neighborhood of each endpoint. To verify normal convergence, bound the absolute cluster sum by the product over cluster sizes d of

```math
|1-t|^d+d |t||1-t|^{d-1}
       +\binom d2 |t|^2|1-t|^{d-2}\max(1,\max_e|z'_e(t)|).
```

At real points in that segment each factor is strictly less than one for $`d\ge3`$, as it is the probability that a binomial variable is at most two. Locally in complex t the factors are uniformly exponentially small for large d since $`|1-t|<1`$, and the remaining finitely many sizes have factors at most one by continuity. The exterior product is at most one. These bounds justify the assertion by the finite mass on H.

For t immediately below $`2\delta`$ the test is determined by the common Z law. By analytic continuation this gives a common answer at $`t=1`$. In (20) every term with any Y cluster has then disappeared. What remains is the generating function of
$`{\rm Thin}_{c/p(a)} F_a`$.
This proves compatibility for **all** the chosen limits: pairwise compare the integrals against exactly the same common Z law, allowing different further subsequences.

For clarity, for each a this determines $`F_a`$ uniquely. Thinning with strictly positive rates is injective on subprobability measures on finite count vectors by the generating function on a smaller polydisk. Choose one limit for each a using the constant bias sequence; all other choices tending to a yield this same $`F_a`$. These masses vary continuously with a. In fact for any sequence converging to a, take a coordinatewise subsequential limit of its $`F`$'s. The rates are uniformly positive, so diverging counts cannot give a fixed finite count vector under the thinning with nonvanishing probability. Thus the limit still has the prescribed thinning at a, proving continuity by uniqueness.

Finally the contribution tested by $`D_{a,n}{\bf1}_{X_n=k}`$ is at most the weighted mass with finite R, no clusters and vector k in any such limit. Indeed $`R(Y)=0`$ at finite n on that part, and **all** edge coordinates are fixed by k. If uniformity in the first line of (7) failed, take violating $`a_n`$, pass to $`a_n\to a`$ and extract these same limits. The bound and continuity give a contradiction. This finishes Lemma 2. $`\square`$

## 7. Passing to the field

The preceding argument proves approximation of any specified law (6) at fixed partition, along the subsequence with identified span. With any prescribed accuracy this holds for all sufficiently large n: a subsequence failing the approximation would itself admit the span and distance extraction of §2. Then (11), increasing J and taking t close to one in the initial regularization, contradicts the failure. The auxiliary targets from the span are forgotten only **after** this step.

Now increase the finite list of targets and refine the dyadic partitions, taking diagonal cutoffs in n. Joint counts and signed interval masses on a finer partition push forward by addition to any coarser partition. The resulting table laws are tight for all the observables by §2. Every limit has the prescribed joint law of all centers and h because the interval and pair counts determine the measures and there are no corresponding boundary atoms. The conditional laws (3) are forced by §2; this also proves uniqueness of the claimed field limit for a given center law. The countable version and Theorem 1 follow. $`\square`$

This result is an existence statement for laws satisfying **exact** finite-table projection tests. The limiting constraints are joint across all target centers. No quantitative rate for approximation or method of efficient sampling is asserted.

[B]: birthday-collisions-with-almost-all-rows-independent.md
[I]: which-birthday-laws-occur-with-one-hidden-row.md
