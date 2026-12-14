# How many marked lengths an analytic family needs
## Sharp global selection on an arbitrary sparse list and a two-cluster stability inequality

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim.*

> **导读**　先给一族平面三障碍台球，参数在一个紧盒子里跑。再任意给一张无限稀的测量清单：每条周期光路经过第三座障碍两次，两段间隔都越来越长而且不等。表与表的距离按一段局部动力学算，不是直接量障碍的形状。
>
> 在非线性条件下，参数有 p 个，就能从清单的任意尾部挑出 **2p+1 条原光路**，同时管住整个族。这些周长的差能线性控制清单中所有充分晚的平均每两次碰撞的路程差。2p 条不够：甚至有一个解析参数盒，只改动一座障碍，随便挑 2p 条都能发生真碰撞。
>
> 本来就可能有两种不同的局部动力学给出相同数据。久而久之，误差会不会在这两个答案附近同时放大？这里证明一个三点不等式：三种方案的最小距离乘最大距离，不超过常数乘测量值的直径。因此误差为 ε 时至多分成两团，每团半径至多是根号 ε 的量级；两团若相隔 D，还能压到 ε/D。
>
> 选点不是从连续区间里随便抽。某些无限子列会对不同的变化各自失明。要不多花一次测量，关键是从同一个零面上读出首个不同的正规型次数，而且在割线缩成切线时也不能跳。

### 1. Results

Consider three disjoint compact convex obstacles in the plane, with real analytic boundaries of positive curvature, and no line meeting all three. Use the exterior billiard. For a cyclic itinerary write L for its perimeter with repetitions counted. Use the double marks of [Osterman, author version, pp. 3–4](https://arxiv.org/pdf/2208.12244):

```math
 w_m=3(12)^{m-1}1,\qquad l_{m,n}=L(w_m w_n),\qquad
                   f_{m,n}=\frac{l_{m,n}}{m+n}.                     \tag{1}
```

The normalization in f is twice the length per collision. A list $`\Lambda`$ consists of **any** sequence of distinct pairs $`m<n`$ with $`m\to\infty`$.

Use compact semianalytic parameter sets of dimension at most p in finite-dimensional real analytic manifolds, with jointly analytic families of tables on neighborhoods. Closed boxes suffice for the sharp examples. Finite disjoint unions are allowed. Assume a **nonlinear base** throughout: in the canonical hyperbolic normal form of the two-step return at the closest-point two-cycle of obstacles 1 and 2, the exponent is not constant as a function of the product of the two coordinates.

We compare the normalized local data

```math
                  \mathcal D=(L_*,C,\lambda,A,\Omega,P)               \tag{2}
```

recalled in §2. Equality means local analytic exact symplectic conjugacy respecting the flight times up to the corresponding coboundary, with labels and phases fixed, near the homoclinic orbit through 3 with alternating tails 12 and its limiting orbit. It does not mean congruence of the tables. Use the sum of absolute values of scalar differences and sup norms of differences of the two germs on a small closed complex disk and bidisk of radius $`\delta`$; write this distance as d. The cut defining (2) is fixed and common. For a finite set J of marks put

```math
                    e_J(U,V)=\max_{\gamma\in J}|f_\gamma(U)-f_\gamma(V)|
```

for tables U,V in the family. With J fixed, using raw perimeters here changes only constants.

**Theorem 1 (selection).** Suppose $`p\ge1`$. There is a tail $`\Lambda_0`$ of $`\Lambda`$ such that in every further tail we can select a set J of at most $`2p+1`$ original marks for which

```math
     \sup_{\gamma\in\Lambda_0}|f_\gamma(U)-f_\gamma(V)|
                               \le C_J e_J(U,V)\quad\text{for all }U,V.   \tag{3}
```

If no nonzero data secant or limiting secant is blind on the list, as defined in §3, we may require also

```math
                      d(U,V)\le C_J e_J(U,V).                          \tag{4}
```

Conversely a blind secant prevents (4) from holding for any finite J taken sufficiently far out. For $`p=0`$ two marks suffice.

For example (4) is available if the ratios $`n/m`$ have two different accumulation values, or if there is an irrational limiting ratio, or if $`n/m\to1`$ or $`\infty`$. It is also available for any fixed affine ray $`n=c m+c_0`$. These assertions follow from §4.

**Theorem 2 (three-point inequality).** For J as in (3), and every triple $`U_1,U_2,U_3`$ in the family,

```math
   \left(\min_{i<j}d(U_i,U_j)\right)
   \left(\max_{i<j}d(U_i,U_j)\right)
                \le C_J\max_{i<j} e_J(U_i,U_j).                      \tag{5}
```

Thus the exact inverse has at most two data values. More quantitatively, any nonempty collection with measured diameter at most $`\epsilon`$ and data diameter $`D>0`$ is covered by two data balls of radii at most

```math
                           C_J\min(\sqrt\epsilon,\epsilon/D).          \tag{6}
```

The square root cannot generally be improved, even locally. All assertions hold for sufficiently small fixed $`\delta>0`$.

**Theorem 3 (sharpness).** For every $`p\ge1`$, there is a connected compact p-box of real analytic tables with injective immersive data, and an infinite list admitting (4), on which **every** selection of $`2p`$ marks fails even to distinguish data exactly. The family can be made in an arbitrarily small neighborhood of a given nonlinear table, changing just obstacle 1 or just obstacle 2. The bound two at $`p=0`$ is also sharp.

One may use in place of p the dimension of the image of the data in a sufficiently long finite Taylor truncation, with the same convention at zero. Selection is existential. There is no uniformity of condition numbers over lists, no a priori prescription of which two tables will be compared, and no claim here about stable reconstruction of unknown boundaries from local data.

**Comparison.** In analytic identification, a count of $`2p+1`$ experiments is classical. See [Sontag, *For Differential Equations with r Parameters, 2r+1 Experiments Are Enough for Identification*, Theorem 1](https://sontaglab.org/FTPDIR/ident-experiments.pdf#page=7) for generic experiments in an analytically parametrized setting. Here the available tests are already fixed on an arbitrary discrete sequence. Even analytic dependence on a continuous extension of the index would not give the result on that sequence. We need quantitative comparison of the original observations, including at singular points, and the lower example uses actual scattering obstacles.

Our billiard inputs are:

* [D, *At most two local dynamics from sparse billiard lengths*](at-most-two-local-dynamics-from-sparse-billiard-lengths.md), Theorems 1–2 and §§2–4.
* [E, *Exact coincidences at the logarithmic offset of an open billiard*](exact-coincidences-at-the-logarithmic-offset-of-an-open-billiard.md), Theorem 1, change of cut in §2, and Lemma 3.

We first describe the analytic spaces used in the proof. The main issue in selecting measurements is treated in §§4–6, the three-point bound in §7, and the sharp examples in §8.

### 2. Marks and convergent germs

Here are the inputs from [D]. On obstacle 1, in canonical coordinates with reversal equal to swap, the return is

```math
      (X,Y)\mapsto(X e^{-\phi(I)},Y e^{\phi(I)}),\quad I=XY,\qquad
      \lambda=\phi(0)>0,\quad
      \Omega(I)=\int_0^I(\phi(s)-\lambda)\,ds .
```

At times $`-b_0,b_0`$ from the visit to 3, for a sufficiently large odd cut $`b_0`$, the excursion graph is

```math
 (I/Y,Y)\mapsto(X',J/X'),\qquad
          2\log Y=\log A+P_I,\qquad 2\log X'=\log A+P_J .
```

Here both transverse coordinates inside the logs are positive, $`A>0`$, P is symmetric, and $`\Omega,P`$ vanish through first degree. The length of the two-cycle is $`L_*`$ and C is the corrected excursion length at zero. For

```math
              k=m-b_0,\quad l=n-b_0,\qquad
              t=e^{-\lambda k},\quad t'=e^{-\lambda l}
```

the following holds for all sufficiently large m:

```math
 \begin{aligned}
 l_{m,n}&=(k+l)L_*+2C+\mathcal F,\\
 \mathcal F
  &=\operatorname{stat}_{x,y}
    \{x(\log(x/A)-\alpha_1-1)+y(\log(y/A)-\alpha_2-1)
                          +k\Omega(x)+l\Omega(y)-P(x,y)\},\\
 x&=At\exp(P_x-k\Omega'(x)),\qquad
 y=At'\exp(P_y-l\Omega'(y)),
               \qquad \alpha_1=\log t,\quad\alpha_2=\log t'.          \tag{7}
 \end{aligned}
```

The scaled critical coordinates $`x/(At),y/(At')`$ are analytic in

```math
                             t,\ t',\ kt,\ lt'                        \tag{8}
```

at zero and start at one. The value is analytic in these variables too, by using the critical equations to remove the logs. The values of the four entries of (8) can be varied by varying $`\alpha_1,\alpha_2,k,l`$ independently.

All this holds uniformly on our compact family on decreasing neighborhoods as necessary: use finitely many of the analytic charts of [D, §2], increase to a common cut by [E, (8)] and shrink the disks. The data agree on overlaps by the uniqueness of the normalized charts or by the identification from all large double marks in [D, §2]. Jointly holomorphic extensions exist locally in parameters on common small neighborhoods of the real compact sets. In particular the functions (1) after normalization are locally uniformly bounded on such complex neighborhoods for all large m. Indeed $`\Re\lambda`$ stays bounded below, and (8) tends to zero uniformly even for $`l/k\to\infty`$. The formula is analytic also on bounded interpolations of the germs with $`A,\lambda`$ in compact positive intervals. This follows by the same implicit equations after extracting (8). Consequently (1) for large m is uniformly Lipschitz in d, by differentiation along the straight interpolation and Cauchy estimates on smaller disks. In applying this last observation one may increase the lower bound for m according to $`\delta`$.

At each fixed mark in this range, write $`F_\gamma(\mathcal D)`$ for its normalized value from (7). We use two facts of [D, Theorems 1–2], valid for **every** infinite sublist:

1. At most two data with at least one nonlinear base can have identical observations, even up to errors smaller than $`e^{-Bn}`$ for every B on a tail depending on B. At a nonlinear base the space of data variations invisible to that precision has dimension at most one; if another distinct candidate exists the space is zero.
2. If an analytic data arc has nonzero first derivative at a nonlinear base, the coefficients of orders one and two of the observed lengths cannot both vanish on a tail.

The second fact allows arbitrary analytic changes of the germs with the required symmetries, not just realizable geometric arcs. Dividing lengths by $`m+n`$ makes no difference to these inputs.

### 3. Finite coordinates and normalized secants

We detail an analytic device used twice, first on the data and then on the observations. The following standard facts about semianalytic sets will be used: closure, finite stratification on relatively compact pieces into connected real analytic manifolds compatible with finitely many given sets, and strict dimension drop on the frontier. See [Bierstone–Milman, Corollaries 2.8 and 2.11 and Remark 2.12](https://www.numdam.org/article/PMIHES_1988__67__5_0.pdf#page=10). We use [analytic curve selection, e.g. Niederman, Theorem 2.5](https://www.numdam.org/article/AIF_2006__56_3_795_0.pdf#page=9). All constructions can use finitely many bounded charts with compact closure inside larger charts.

Let $`g_i`$ be a countable list of real analytic functions near our parameter set K, locally uniformly bounded on common complex neighborhoods. In two parameter variables write $`h_i=g_i(u)-g_i(v)`$. There is a finite vector g of original functions, with

```math
                 \sup_i |h_i|\le C |g(u)-g(v)|.                      \tag{9}
```

Moreover the normalized secants can be treated on the compact semianalytic set

```math
 \mathcal X_g=\overline{\left\{(u,v,w):u,v\in K,\
      g(u)\ne g(v),\quad w=\frac{g(u)-g(v)}{|g(u)-g(v)|}\right\}}.       \tag{10}
```

Here finite vector norms are Euclidean. Each $`h_i/|g(u)-g(v)|`$ extends continuously to (10), given locally by real analytic functions on neighborhoods common to all i. At every point of (10) at least one component of the resulting list is nonzero, since those corresponding to g give w. The dimension is at most $`2p`$, and the added boundary has dimension at most $`2p-1`$; the graph before closure is semianalytic by the unit sphere and directed proportionality equations.

To prove these assertions, at each pair take the ideal generated by the $`h_i`$ in the local ring of real analytic germs. It has finitely many generators from the list by Noetherianity. The series

```math
                           \sum_{i\ge1} h_i z^i
```

belongs at that pair and $`z=0`$ to the extended ideal, since its truncations do and one may use [Krull intersection](https://stacks.math.columbia.edu/tag/00IP) on the quotient by the ideal. Consequently all the $`h_i`$ are linear combinations of the same generators with analytic multipliers on a common smaller neighborhood: take z coefficients of the finite representation. Take the union of the finite lists in a finite cover. This proves the extension assertion by contracting those multipliers with w, consistently by density.

For the uniform estimate (9), for every real $`\ell^1`$ sequence a the sum $`\sum a_i h_i`$ belongs to the same local ideal. Indeed its jet of each finite order is a limit of jets in the ideal, a closed linear subspace in the finite jet space. Apply Krull intersection again. If (9) failed we could take a sequence of pairs approaching a fixed pair with the ratios unbounded; simultaneous zero of the denominator and nonzero numerator is already excluded. For each fixed a the corresponding ratios for the sums are bounded along this sequence by local ideal membership. The uniform boundedness principle on $`\ell^1`$ gives a contradiction. If the graph in (10) is empty, the assertions involving points of that graph are vacuous.

Apply this construction to the scalars and Taylor coefficients in (2), weighting each coefficient of degree j by $`R^j`$ for a sufficiently small fixed R. Write g for the resulting finite data vector. Its difference norm is equivalent to d for $`\delta<R`$ sufficiently small: one direction is Cauchy's inequality and the other sums (9) with weights $`(\delta/R)^j`$, with at most $`j+1`$ terms of degree j for either germ. We can and do use a fixed such $`\delta`$ when choosing the initial range of marks. The normalized data differences extend to (10) as nonzero variations, continuously in the germ norm on any smaller radius, since (9) bounds the coefficient tails. At a point where the data coincide denote the resulting variation by V. It has the prescribed orders of vanishing and symmetry. The normalized mark differences

```math
             \frac{F_\gamma(\mathcal D(u))-F_\gamma(\mathcal D(v))}
                       {|g(u)-g(v)|}                                \tag{11}
```

extend there by $`DF_\gamma(\mathcal D(u))V`$. Indeed for the marks under consideration this follows by analytic dependence in (7), or by integrating the differential. The extensions on (10) are again locally analytic on common neighborhoods: the representation by the generating series above has coefficients growing at most geometrically in i. For germ coefficients one can use a single analytic series in the actual germ variables, grouping by total degree, so that the growth is at most geometric in degree. Thus the normalized germ differences on (10) have locally jointly analytic formulas on small disks. Use the differential integral in (7) with these differences as directions, shrinking once and raising the lower bound for m if needed. In particular no smoothness of a parametrization of the data image is needed.

A nonzero secant means an actual difference of distinct data in the family. A limiting secant means one of the nonzero variations just described at coincident data, up to a nonzero scalar. We call either **blind on a list** if (11) vanishes for all sufficiently late marks of that list. This definition does not depend on a choice among sufficiently large finite coordinates, by equivalence of the norms and compactness. A blind secant precludes (4) on any finite selection in its blind tail, by (11) and its continuity.

For the dimension refinement in §1, the image of g suffices. It has the dimension of the image of every larger truncation by the Lipschitz comparison above (or stratification). By the [fiber-cutting lemma of Bierstone–Milman, Lemma 3.6](https://www.numdam.org/article/PMIHES_1988__67__5_0.pdf#page=14) applied to the graph of g, finitely many smooth semianalytic pieces projecting immersively to the g coordinates cover the image. Take their closures in the graph as the parameter set, of dimension at most the image dimension. All data and all sufficiently late measurements are represented. Limiting data secants are also preserved up to scale, by compactness and (9). Thus we can work directly with a parameter set of dimension at most p as above.

### 4. An infinite zero set forces identities on its whole tail

For a point of (10) in data coordinates consider its response (11). If this is zero infinitely often, call the set of all its zeros on the list an **exceptional set**. We need both a pointwise and a uniform statement about these sets.

By [D, §§2–3] all four scalar data coincide in such a comparison, or have zero variations. Write

```math
 B=(\Omega_1-\Omega_0)/s,\qquad Q=(P_1-P_0)/s,\qquad
 s=|g(u)-g(v)|
```

with indices ordered so these are the normalized differences in (11). For $`s=0`$ use the corresponding limiting variations. At least one germ is nonzero. Suppressing normalization by $`m+n`$, the response H is the integral over linear interpolation of the germs of

```math
                        k B(x)+l B(y)-Q(x,y)                         \tag{12}
```

at the critical points of (7); at $`s=0`$ just use the one critical point.

On the entire exceptional set the following hold:

```math
 \begin{gathered}
  l/k\to c=a/b>1,\qquad (a,b)=1,\qquad r=ck-l\to+\infty,\qquad
  z=e^{\lambda r},\\
  q=\operatorname{ord}B=\min_{Q_{id}\ne0}(i+cd)<\infty,\qquad
  j=\max\{d:i+cd=q,\ Q_{id}\ne0\}>0,\qquad k\asymp z^j .              \tag{13}
 \end{gathered}
```

Here $`Q_{id}`$ is the coefficient of $`x^iy^d`$. In fact every infinite subset has a further subsequence with these properties by [D, Lemma 4]. The value c is unique for the given B,Q: decreasing it strictly lowers the minimum at any minimizing term with positive d. This proves the assertion on the whole set by subsequences (the constants in the last comparison can also be read off from (14) below). In particular $`r/\log k\to1/(\lambda j)`$.

Fix such a response and its exceptional set $`\mathcal A`$. Put $`t=T^b,\ t'=T^a z,\ l=ck-r`$. Keep $`T,z,k,r`$ independent during analytic calculations. By (7),(12) as in [D, (13)],

```math
 \begin{aligned}
 \frac{H}{A^q B_q T^{bq}}
     &=k-P_0(z)+\sum_{h\ge1}T^h U_h(k,z,r),\\
 P_0(z)&=(A^q B_q)^{-1}\sum_{i+cd=q}Q_{id}A^{i+d}z^d .               \tag{14}
 \end{aligned}
```

The coefficients $`U_h`$ are polynomials. Their degrees are at most $`C(h+1)`$ and their coefficient sum norms at most $`C^{h+1}`$. Indeed expand the analytic scaled equations (8) and substitute the monomials and linear factors just displayed. Only orders at most $`h+bq`$ can enter, and the single outside factor k or l in (12) is harmless.

**Lemma 4.** There is an implicit function

```math
          k=\mathcal K(T,z,r)=P_0(z)+\sum_{h\ge1}T^h K_h(z,r)          \tag{15}
```

with polynomial coefficients, converging absolutely for

```math
                  |T|\le C^{-1}(2+|z|+|r|)^{-C}.
```

On $`\mathcal A`$, (15) holds exactly from some point on, with the physical $`T=e^{-\lambda k/b}`$. Moreover after discarding a **fixed** initial part of $`\mathcal A`$, the following property holds. For any two analytic parameter arcs based in the compact family and any fixed nonnegative order of differentiation, consider the corresponding coefficient of the difference of the lengths on the two arcs. If it vanishes for infinitely many marks in $`\mathcal A`$, it vanishes on the entire retained part. This includes order zero, and applies to (11) at every point of the compactified secant space.

*Proof.* In $`|k-P_0(z)|\le2`$ the series correction in (14) has modulus at most $`1/4`$ on the indicated T disk if C is large. On the unit disk about $`P_0(z)`$ solve by contraction, using Cauchy's estimate in k. The solution is analytic, with polynomial coefficients by recursion. The series is absolutely convergent on decreasing the T radius by a factor two. On the physical set (13) makes the correction $`o(1)`$ at the actual k directly by the bounds in (14), so the implicit solution gives the exact identity. Cauchy's estimate in T gives

```math
                |K_h(z,r)|\le [C(2+|z|+|r|)^C]^{h+1}.               \tag{16}
```

Substitute (15) in the length formula for **another** table. Denote the exponent there by $`\lambda'>0`$ and put $`v=\lambda'/\lambda`$. Use

```math
   k=\mathcal K,\quad l=c\mathcal K-r,\qquad
              t_{\rm new}=T^{bv},\quad t'_{\rm new}=T^{av}z^v .       \tag{17}
```

This is an identity at the retained physical marks, not a prescription that T must equal the exponential of $`\mathcal K`$ at other arguments. Differentiations in the new parameters at fixed physical marks precede substitution: derivatives of the two exponentials introduce powers of k and l, which become powers of the first two expressions in (17).

For clarity, the resulting series can be grouped in powers $`T^\sigma`$ with $`\sigma`$ in the additive semigroup generated by $`1,bv,av`$, using the value of v at the arc origin. Each coefficient is a finite sum of

```math
                              c_{\beta d} z^\beta r^d
```

with nonnegative real $`\beta`$ and nonnegative integer d. This follows from (8), (15) and (17); at any fixed order in T only finitely many source orders enter. The same description holds for the difference from two arcs, using both sets of generators. No rational relation between their exponents is necessary.

The expansions are absolutely convergent in the following sense, uniformly in the choice of the base points as regards the starting mark. Replace T by a positive $`T_0=C^{-1}(2+z+r)^{-C}`$ with C sufficiently large, on the physical positive range. The absolute series of (15) at $`T_0`$ is polynomially bounded in $`2+z+r`$ by (16). With this bound in place of $`\mathcal K`$, the arguments (8) in the new formula are strictly inside common convergence radii by the upper and positive lower bounds on v. We may take half those radii. Every fixed differentiation still gives absolute convergence there, since derivatives of the analytic coefficients use the same smaller disks and the additional polynomial factors from differentiating exponentials are of fixed degree. For each given arc and order the total absolute sum is bounded by a polynomial in $`2+z+r`$, with constants and degree allowed to depend on them. This proves the assertion without requiring a uniform bound for all derivatives. On $`\mathcal A`$ we have $`T<T_0`$ eventually, independently of arc and order.

If a first nonzero coefficient occurs at $`\sigma`$, it is asymptotic to a nonzero constant times $`z^\beta r^d`$ at $`z=e^{\lambda r}`$, by taking the largest exponent and then the largest degree. There is a gap to the next possible exponent $`\sigma'>\sigma`$ since the semigroups are locally finite. The tail is bounded by the absolute sum at $`T_0`$ times $`(T/T_0)^{\sigma'}`$. It cannot cancel the first term as $`z+r=O(k)`$ whereas T decays exponentially in k. Infinitely many zeros therefore force all coefficients to vanish. Absolute convergence gives zero at every retained mark. Normalization by $`m+n`$ is immaterial.

Finally any added point of (10) can be approached by an analytic arc in its proper graph, by curve selection. The denominator along the arc has a finite order, since it is the norm of a non-identically-zero analytic vector; take the positive side. The limiting value of (11) is the coefficient at that order divided by the leading coefficient of the denominator. This proves the last assertion. $`\square`$

It follows that any two exceptional sets either have finite intersection or differ by only a finite set. Indeed apply Lemma 4 in each direction. We call sets in the second case of the same type. On a retained set $`\mathcal A`$ as in that lemma the points of (10) where the response vanishes infinitely often in $`\mathcal A`$ form the compact set

```math
               Z_{\mathcal A}=\bigcap_{\gamma\in\mathcal A}
                                   \{\,\text{(11) at }\gamma=0\,\}.     \tag{18}
```

We now use the letter $`\mathcal A`$ also for its retained part.

### 5. One mark outside the type

The key fact is uniform over (18). Pointwise eventual nonvanishing would not suffice.

**Lemma 5.** Let $`\mathcal A,\mathcal B`$ be of different types, with $`c_{\mathcal A}\le c_{\mathcal B}`$ in (13). Every sufficiently late mark in $`\mathcal B`$ is nonzero in (11) **everywhere** on $`Z_{\mathcal A}`$.

*Proof.* The c for any point of (18) is that of $`\mathcal A`$. The possible $`\lambda`$'s split (18) into finitely many compact groups, since $`\lambda j=\lim(\log k)/r`$ is fixed and $`\lambda`$ is bounded below. Within one group the variables in (14) are common. All its implicit graphs (15) agree as series: if two differed, the first differing polynomial evaluated at the common physical arguments would dominate all subsequent terms by (16), as in Lemma 4. In particular the polynomial $`P_0`$ is common.

We claim that q in (13) is locally constant within the group, even at limiting secants. Work on a bounded patch of the common graph, first using arbitrary small positive T and bounded positive z and bounded r. In coordinates $`(\alpha_1,\alpha_2,k,l)`$ as in (7), a common normal covector is

```math
  N=d\big[k-\mathcal K(T,z,r)\big],\qquad
  T=e^{\alpha_1/b},\quad z=e^{\alpha_2-c\alpha_1},\quad r=ck-l.
```

The gradient of H is a nonzero multiple of N for sufficiently small T for each comparison: H vanishes on the graph and in direction $`(0,0,1,c)`$ its derivative starts with $`A^qB_q T^{bq}`$ by (14).

For an actual secant of endpoints 0 and 1, let $`x_i,y_i`$ be their critical coordinates at this common argument. Define

```math
       a_x=\int_0^1\Omega'_0(x_0+u(x_1-x_0))\,du
```

and similarly $`a_y`$. At a limiting secant use the coincident base data and $`x_1=x_0,\ y_1=y_0`$. Then

```math
                 \frac{N_l+a_y N_{\alpha_2}}{N_k+a_x N_{\alpha_1}}
                                =\frac{B(y_1)}{B(x_1)} .              \tag{19}
```

In fact the stationary gradient of $`\mathcal F`$ is
$`(-x,-y,\Omega(x),\Omega(y))`$. In the k component of the difference, the **integrated** slope times the first component cancels exactly the change in $`\Omega_0`$ due to movement of x. After division by s the result is $`B(x_1)`$; similarly for y. Differentiation gives the same identity for a limiting secant. Using just the tangent slope at one endpoint for an actual secant could leave an error of lower order than the signal.

Set $`z=1,\ r=0`$. The left side is analytic in T at zero and all its Taylor coefficients vary continuously on the group. Indeed $`N_k=1-c\mathcal K_r\to1`$, the log derivatives in the other components are bounded, and $`a_x\to0`$. The critical equations with bounded k,l are uniform. By the right side its expansion begins **exactly** with

```math
                              T^{(a-b)q}                              \tag{20}
```

with coefficient one. At a limit point q is finite. Its first coefficient one cannot be the limit of zeros from greater q, and any smaller q persisting along a subsequence would put a coefficient one below the first nonzero order. Thus q is locally constant as claimed. In particular there are finitely many q and, on each piece, $`|B_q|`$ is bounded away from zero by the continuity of normalized coefficients on (10). The estimates (14)–(16) now hold uniformly on each piece, by compactness, the bounded analytic germs in (12) and the fixed finite orders.

If $`c_{\mathcal B}>c_{\mathcal A}`$, along $`\mathcal B`$ we have $`z\to0,\ |r|=O(k)`$ in the variables for $`\mathcal A`$; (14) is $`k-O(1)+o(1)`$. If the slopes agree, on $`\mathcal B`$ the variables z and r for each group are at most polynomial in k, by (13) for $`\mathcal B`$. A zero of any response in the group would therefore imply $`|k-P_0(z)|<1`$ and hence exact membership in the common graph by the uniform contraction. If this happened infinitely often, a fixed representative of one of the groups would vanish infinitely often in $`\mathcal B`$, contradicting the distinct types. This proves the lemma. $`\square`$

### 6. Selecting the original experiments

Here is the dimension argument to be used below. Suppose X is a compact semianalytic set of dimension at most h, with functions analytic locally on common neighborhoods, and an infinite sequence of these functions is eventually nonzero at each point. We can choose $`h+1`$ functions with no common zero, starting arbitrarily late. Indeed, stratify X into finitely many connected analytic manifolds and choose a witness point in each. A single sufficiently late function is nonzero at all witnesses. On each stratum its zero set has strictly smaller dimension, by analyticity. Intersect and repeat, using compatible stratifications. Compactness gives a positive lower bound on the maximum absolute value of the selected functions. We will also use the argument on sets already cut by finitely many equations.

First suppose **no** secant in data coordinates is blind on $`\Lambda`$. If no exceptional set exists, apply this argument directly to (10),(11) with $`h=2p`$. The positive bound gives (4), and hence (3) by §2. The same argument applies whenever an infinite sublist has finite intersection with every exceptional set. If there is just one type, take the complement of a representative: it is infinite by absence of a blind secant, and has that finite-intersection property.

If there are at least two types, take $`\mathcal A,\mathcal B`$ as in Lemma 5. We may discard finite parts freely. For $`p>0`$, by passing to the fiber-cutting pieces of §3 we may assume that on the parameter set, outside a set of dimension strictly less than p, g is immersive on each p-dimensional stratum. Indeed keep the immersive pieces themselves and separate off their frontiers. If the parameter dimension drops below p, the argument below uses no condition on the lower strata.

Stratify (10) compatibly with these pieces in the two factors and with the proper graph. On a stratum of dimension $`2p`$ there must be a point not in $`Z_{\mathcal B}`$. In fact every such stratum is in the proper graph by the boundary dimension bound; locally its projection contains an open subset of a product of p-dimensional parameter strata. If it were all blind, fixing the first parameter would allow a second parameter ranging over an open set of distinct data with identical listed lengths throughout the retained $`\mathcal B`$. This contradicts [D, Theorem 1]. Choose these finitely many witnesses. By Lemmas 4–5 one sufficiently late mark from $`\mathcal B`$ is nonzero at all witnesses **and** everywhere on $`Z_{\mathcal A}`$. Its zero set is compact semianalytic of dimension at most $`2p-1`$, and on this set the sequence from $`\mathcal A`$ is pointwise eventually nonzero. Another $`2p`$ marks therefore give (4). At $`p=0`$ use the first mark just to remove $`Z_{\mathcal A}`$ and a second one for the rest. As before (4) yields (3).

It remains to treat the possibility of a blind data secant on $`\Lambda`$. The list then lies eventually in a single exceptional set. Keep a fixed tail $`\Lambda_0`$ where Lemma 4 holds, including its assertion for **all orders** of arc coefficients. Replace the data coordinates in §3 by the countable family

```math
                         (f_\gamma)_{\gamma\in\Lambda_0}.
```

The hypotheses hold by §2. Take the finite generating vector g and space (10) for this new family. We claim that **every** point of this space has eventually nonzero normalized response. On the proper graph this follows by Lemma 4 with order zero: infinitely many zeros would force all responses on $`\Lambda_0`$ to vanish, including those for g. At any added point use an arc from the proper graph as in the last paragraph of the proof of Lemma 4. Its coefficient at the denominator order likewise cannot vanish on an infinite sublist, since again the normalized g components form a unit vector. The dimension argument now gives $`2p+1`$ marks controlling the finite vector differences, hence all the differences on $`\Lambda_0`$ by (9). If the graph is empty all these measurements are constant, and one mark suffices. This completes Theorem 1.

Notice that selecting a generating list in a local ring alone does not bound its size by $`2p+1`$. Nor can a dimension argument for arbitrary analytic functions on a discrete index set by itself ensure a single next measurement works for every current stratum.

### 7. Stability for three moving tables

Work in the finite **data** coordinates g of §3; it suffices to prove (5) in their equivalent Euclidean distance. Suppose this fails. By compactness and analytic curve selection there are three analytic arcs in the family, parameter $`\tau\downarrow0`$, pairwise data-distinct at positive $`\tau`$, such that the largest measured discrepancy on J is little-oh of the product in (5). Indeed take the violating triples with a positive fourth variable tending to zero bounding the ratio, use squares and split according to the pairs giving the minimum and maximum. All these conditions are semianalytic. By (3) the same little-oh conclusion holds for every fixed mark on $`\Lambda_0`$.

Let r be the order of the smallest data distance and u the order of the largest, so $`r\ge u\ge0`$. These are orders of differences in g, hence orders of data differences as analytic germs: coefficient bounds follow from (9), and at least one of the finite coordinates attains the order. In particular every measured pair difference on the retained list is $`o(\tau^{r+u})`$.

If $`u=0`$, there are two distinct limiting data with equal observations. Three distinct limits are excluded by [D, Theorem 1], so $`r>0`$. The closest two arcs give a nonzero variation invisible along the list, by taking their order-r difference at their common limit. This too is excluded by [D, Theorem 1] in the presence of the other candidate.

Thus all arcs meet at common data $`D_0`$, with $`u>0`$. Relabel so that

```math
      D_1=D_1(\tau),\quad D_2=D_1+\tau^r V(\tau),\quad
                         D_3=D_1+\tau^u W(\tau),                    \tag{21}
```

where $`D_i`$ denotes the data, and both constant vectors $`V_0,W_0`$ are nonzero. If $`u=r`$, $`W_0\ne V_0`$ as well. All these are jointly analytic germs on smaller disks. In what follows let F be any one measurement from the tail, using (7). The vectors $`V_0,W_0`$ are both in the common differential kernel, so are proportional by [D, Theorem 1]. Choose a scalar or Taylor coefficient functional L with $`L(V_0)\ne0`$, and set

```math
           a(\tau)=L(W(\tau))/L(V(\tau)),\qquad
                       R(\tau)=W(\tau)-a(\tau)V(\tau).
```

Thus $`W_0=a_0 V_0`$, with $`a_0=a(0)\ne0`$. Subtract the two measured secants after dividing them by the two **different** powers in (21). Taylor expansion gives

```math
  DF(D_1)R(\tau)+\frac{\tau^u}{2}
       (a_0^2-{\bf1}_{r=u}a_0)D^2F(D_0)[V_0,V_0]=o(\tau^u).         \tag{22}
```

Indeed $`(F(D_3)-F(D_1))/\tau^u=o(\tau^r)`$, while the other quotient is $`o(\tau^u)`$. The dependence of $`D_1`$ on the parameter is retained in the first differential.

If R had a first nonzero term below order u, its coefficient would be in the common kernel as well as annihilated by L, which is impossible. At order u divide (22) by $`b=a_0^2-{\bf1}_{r=u}a_0\ne0`$. We have shown that on the analytic data arc

```math
              D_0+\eta V_0+\eta^2[\tau^u]R/b
```

the coefficients of orders one and two of **all** the observations vanish. This contradicts [D, Theorem 2]. This use of an abstract data arc is why it is useful that the second variation obstruction in [D] does not require an arc of tables. The proof of (5) is complete.

To see (6) pass to the closure and choose a pair realizing D. Apply (5) with each additional point to obtain a cover with radius $`C_J\epsilon/D`$ (enlarge the constant if needed). For $`D\le\sqrt\epsilon`$ use the diameter instead. The square root is sharp as a uniform scale for two centers. In the real one-parameter example of [D, §8] all first length variations vanish on the list while the data derivative is nonzero. The parameters $`-\tau,0,\tau`$ have pairwise data distances comparable to $`|\tau|`$, yet measured diameter $`O(\tau^2)`$ for every finite sublist. In fact this last estimate is uniform for the normalized tail by analyticity as in §2.

### 8. Why twice the dimension can fail

Fix any nonlinear table and the obstacle to vary, 1 or 2. Let $`D=2p`$, $`p\ge1`$. Use [E, Lemma 3] at a fixed sufficiently remote cut. We may keep fixed the site and tangent of the two-cycle on the varying obstacle, hence $`L_*`$, and also

```math
              C,\ \lambda,\ A,\quad \Omega_{\le D+2}.
```

We may prescribe the Taylor coefficients of P through degree $`D+2`$ near their original values with just the required symmetry and vanishing. Indeed the differential in [E] is onto by finitely many real trigonometric polynomial radial directions, so restrict to an invertible minor and use analytic local inversion. The resulting family can be taken so small that the base stays nonlinear, even if its first nonlinear term has higher degree.

Take a connected compact box of parameters $`(s,z)\in[-2,2]\times[-1,1]^{p-1}`$. Change the D coefficients $`P_{i0}`$, $`2\le i\le D+1`$, by a fixed small positive factor times

```math
                         (s^2,\ s^3-s,\ z,\ sz).                    \tag{23}
```

Change $`P_{D+2,0}`$ by the same factor times s. Make the symmetric changes to $`P_{0i}`$, leaving all other prescribed coefficients unchanged. These data are injective and immersive on the box. However (23) alone has a transverse double point at $`(1,0),(-1,0)`$: the two s derivatives in the first two coordinates are independent and the two z blocks in the remaining coordinates give the sum and difference. Therefore in a small closed ball about zero the D differences

```math
                       \beta_i=\Delta P_{i0},\qquad 2\le i\le D+1
```

are analytic coordinates for pairs near those two distinct parameters. The pairs in this ball have distinct full data throughout.

Use the ray $`l=Q k`$ with a fixed integer $`Q>D+4`$ in (7). Uniformly in that ball, the raw length difference has the form

```math
    -\sum_{i=2}^{D+1} b_i(k,\beta)\beta_i + e(k,\beta),\qquad
    b_i=(At)^i(1+O(k t)),\qquad |e|\le C t^{D+2},\quad t=e^{-\lambda k}.
                                                                         \tag{24}
```

Indeed integrate (12) without normalization on the straight segment between the two data. For $`b_i`$ integrate $`x^i+y^i`$; the $`y^i`$ term is harmless since $`t'=t^Q`$. The extra pure term of degree $`D+2`$ contributes at most the stated error, and the unspecified exponent terms are $`O(k t^{D+3})`$. These are analytic functions of $`\beta`$.

Choose **any** D distinct sufficiently late marks on this ray, writing $`t_1>\cdots>t_D`$. Let M have rows $`(b_i(k_j,\beta))_i`$. The determinant of its leading matrix in (24), in absolute value and apart from fixed powers of A, is

```math
   \prod_j t_j^2 \prod_{j<h}(t_j-t_h)
        \ \ge\ (1-e^{-\lambda})^{D(D-1)/2}
                        \prod_{j=1}^D t_j^{D+2-j}.                  \tag{25}
```

The last product assigns the highest power to the largest $`t_j`$, and bounds every permutation product from above as well. Therefore the relative errors in (24) give an error in the determinant which is little-oh of the last product as $`k_1\to\infty`$, uniformly in the other marks. Replacing any column by the error column gives an absolute determinant at most C times that product times $`t_1`$: in each permutation the replacement increases the exponent in its row by at least one. Cramer's rule gives

```math
                        |M^{-1}e|\le C t_1 .
```

The continuous map $`\beta\mapsto M(\beta)^{-1}e(\beta)`$ sends the chosen ball into itself for sufficiently late first mark. By Brouwer's theorem it has a fixed point. The two tables there have **exactly** equal lengths at all D marks.

Discarding a fixed initial segment ensures failure for every D-subset of our list, and hence for smaller subsets as well. The fixed ray admits no blind data secant by (13), so (4) holds with $`D+1`$ marks. This proves Theorem 3 for positive p.

For dimension zero take two pairs from the exact constructions of [E, Theorem 1] with different rational limiting slopes $`c>1`$, both pairs nonlinear by taking small changes. Apply a common dilation to one pair if needed so the two pairs have different $`L_*`$ values. Use the union of the two exact lists. No single mark distinguishes all four data values. There can be no blind data secant on the union by (13); at dimension zero there are no limiting secants. Thus two are sufficient and necessary. $`\square`$

The selection statement deliberately concerns a tail, not all the finitely many arbitrary initial marks that might have been placed in a list before its asymptotic regime. The lower bound, in contrast, can use a list all of whose marks already lie arbitrarily far out.
