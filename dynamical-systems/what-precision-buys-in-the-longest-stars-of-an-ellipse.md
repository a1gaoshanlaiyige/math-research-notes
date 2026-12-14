# What precision buys in the longest stars of an ellipse
## Sharp rates for arbitrary sets of labels under containment, and an obstruction beyond analyticity

*Research draft. Not externally reviewed or formally verified. No priority claim.*

> **导读**　对于一张已知放在椭圆里的凸桌，逐个测量奇数 q 边、绕 $`(q-1)/2`$ 圈的最长星形周长。如果测到的数与椭圆差不多，最多能把桌子削掉多少？
>
> 在固定解析带与界的条件下，若测量截至 N、每个读数的绝对误差不超过 $`\exp(-H)`$，最坏误差的负对数与
>
> **N²、√(NH)、H 的四分之三次方这三个数中的最小值**
>
> 同阶。即使测遍全部奇数边数，误差仍可能明显大于仪器误差。若只测有限多项且毫无误差，负对数与**所测边数的总和**同阶。正文还给出任意稀疏抽样的精度公式。
>
> 难点在于，每个 q 都只知道最大值，不知道在哪里取得。不同边数的最优多边形可以各选自己的相位，顶点还可能挤在一起。我们证明任意选择下仍有足够多可用的顶点；反过来，同一相位下所有边数的顶点高度聚集，恰好可以用来隐藏误差。若把解析性降为任意大于 1 阶的 Gevrey 正则性，甚至能在一段开弧上动刀而保持全部读数精确不变。
>
> **内含是精度上界的前提。** 这里不把该速率外推到可以同时向内、向外形变的情形。

### 1. Results

Let E be the filled ellipse with semiaxes $`1,b`$ for fixed $`0<b<1`$. For odd $`q\ge3`$, let $`L_q(B)`$ be the largest perimeter of an inscribed q-gon in a smooth strictly convex table B of positive curvature, with winding $`(q-1)/2`$. Consecutive positive lifts in the normal angle have increments in $`[0,2\pi]`$ totaling $`\pi(q-1)`$. Repetitions are allowed. These are Euclidean lengths, not the affine action of symplectic billiards.

Take a nonempty set $`\mathcal Q`$ of labels q; it can be finite or infinite. Fix $`R,M>0`$. Range over tables satisfying
```math
 \begin{gathered}
    B\subseteq E,\qquad d(x)=h_E(x)-h_B(x),\qquad
     d\text{ holomorphic with } |d|\le M\text{ on }|\Im x|<R,\\
    |L_q(E)-L_q(B)|\le \exp(-H)\qquad(q\in\mathcal Q).
 \end{gathered}                                                        \tag{1}
```
Here h denotes the support function in outward normal angle x, and $`H\ge1`$. Define the uncertainty radius $`\mathcal R(\mathcal Q,H)`$ as the supremum of the Hausdorff distance $`\|d\|_\infty`$ in (1). All constants may depend on $`b,R,M`$ but not on the labels, H, or the competing table.

For integers $`j\ge1`$ write $`q_1(j)<q_2(j)<\cdots`$ for the members of $`\mathcal Q`$ at least j. Define
```math
 \begin{split}
 n(j)&=\max\big(\{{\bf1}_{q_1(j)\ {\rm exists}}\}
                 \cup\{k\ge1:q_k(j)\ {\rm exists},\ k q_k(j)\le H\}\big),\\
 S(T)&=\sum_{j=1}^T n(j),\qquad
 T_0=\max\{T\in\mathbb N:T S(T)\le H\},\qquad
 J=S(T_0).
 \end{split}                                                          \tag{2}
```
The function n is nonincreasing, $`1\le n(1)\le\sqrt H`$, and $`T_0`$ exists. The separate first label in (2) matters: even a single label far beyond H carries information.

**Theorem A (arbitrary sampling).** There are constants $`c,C>0`$ such that
```math
      c\exp(-C J)\le\mathcal R(\mathcal Q,H)
                                  \le C\exp(-c J).                    \tag{3}
```
The lower bound still holds if distance is taken modulo Euclidean motions, the table is required to share the two reflection axes and the longest diameter with E, and any prescribed fixed real $`C^r`$ neighborhood of E, r finite, is imposed (with constants allowed to depend on the neighborhood). No small perturbation assumption is needed for the upper bound.

**Corollary B.**

1. For **exact** readings on a finite set, (3) holds with $`J=\sum_{q\in\mathcal Q} q`$. For exact readings on any infinite set the only table in (1) is E.
2. For all odd labels through $`N\ge3`$, one may replace J in (3) by
```math
                       \min\{N^2,\sqrt{NH},H^{3/4}\}.                \tag{4}
```
For all odd labels without cutoff, use $`H^{3/4}`$.
3. For labels $`3,9,27,\ldots`$, use $`\sqrt{H\log(2+H)}`$. For one label $`q\ge\sqrt H`$ use $`\sqrt H`$. Thus exponentially thinning the labels and taking only one very large label give different rates.

**Proposition C.** If strip analyticity is replaced by Gevrey regularity of any prescribed order greater than one, there are infinitely many nonelliptic $`B\subset E`$, arbitrarily close to E in any fixed real $`C^r`$ norm, with both reflection symmetries and **all** the $`L_q`$ of E exactly unchanged. In contrast, in any quasianalytic class for the support difference the exact infinite-set conclusion under containment remains true.

**Context.** For the maximal marking see [Huang–Kaloshin–Sorrentino, §1](https://arxiv.org/pdf/1603.08838#page=3); for isoperimetric comparisons under a different prior see [Baranzini–Bialy–Sorrentino](https://arxiv.org/abs/2509.06915). The results here concern the radius around one known ellipse, not reconstruction of two unknown tables from noisy pairwise comparisons. The containment prior lets near equality force contact with a maximizing family. The analytic argument does not use a local normal form, a transversality hypothesis on the competitor, or the theorem on sparse recognition without containment.

### 2. Elliptic clocks and the cost of missing a chord

Use $`e=\sqrt{1-b^2}`$, $`A=\operatorname{arctanh}e`$, and write $`X(\theta)`$ for the point on E with normal angle $`\theta`$. Here are the reference formulas; see also [Huang, §2, (2)–(6)](https://arxiv.org/pdf/2610.24848v3) and the [confocal calibration](which-inscribed-stars-single-out-an-ellipse.md), §2. Jacobi functions use parameter m. For each q there are $`0<\lambda_q<b`$, $`m_q=e^2/(1-\lambda_q^2)`$ such that, with $`K_q=K(m_q)`$ and $`A_q=K_q/q`$,
```math
 \begin{split}
   \exp(i\phi)&=(\operatorname{sn}-i\operatorname{cn})(v\mid m_q),
  \qquad \theta=\arg(b\cos\phi,\sin\phi),\\
   \mathcal T_q:\quad v&\longmapsto v+2K_q-2A_q,\qquad
  \lambda_q=b\operatorname{sn}(K_q-A_q\mid m_q),\\
  A_q&=F(\arcsin(e/\sqrt{m_q})\mid m_q).
 \end{split}                                                          \tag{5}
```
The map $`\mathcal T_q`$ takes the normal at one vertex to the next and is lifted with increments in $`(0,2\pi)`$. Each phase gives a closed reflecting polygon. The magnitude of the normal component of its edge at the endpoint of angle $`\theta`$ is
$`\lambda_q/\sqrt{1-e^2\cos^2\phi}`$; the tangential component is positive. One can select a solution for $`m_q\in(e^2,1)`$ directly by the last equation, comparing $`K(m)/q`$ and the incomplete integral at the two ends. Indeed $`\operatorname{sn}(K-A)=\operatorname{cn}(A)/\operatorname{dn}(A)`$ in a common parameter, giving the equation for $`\lambda_q`$. These identities are the usual confocal parametrization with shifted angular origin. Only their explicit formulas, not uniqueness of the parameter, are needed.

Here is a direct check of the confocal directions. Put $`J_q=K_q-A_q`$, $`s=\operatorname{sn}(J_q)`$, $`w=v+J_q`$, $`r=\operatorname{sn}(w)`$ and $`D_*=1-m_q r^2 s^2`$. For the two eccentric angles let a be their mean and d their positive half-difference. The [Jacobi addition formulas](https://dlmf.nist.gov/22.8) give
```math
       \cos^2 a=\frac{r^2(1-m_q s^2)}{D_*},\qquad
       \sin^2 d=\frac{s^2(1-m_q r^2)}{D_*}.
```
For instance, sums of the two sines and of the two cosines are $`-2\operatorname{cn}(w)\operatorname{cn}(J_q)/D_*`$ and $`2r\operatorname{cn}(J_q)\operatorname{dn}(J_q)/D_*`$. Since $`e^2(1-m_q s^2)=m_q(1-s^2)`$, $`\sin^2 d=s^2(1-e^2\cos^2 a)`$. The chord is directed along $`(-\sin a,b\cos a)`$, proving the normal component claim. The tangential sign is positive at $`w=0`$ and cannot change because $`\lambda_q<b`$.

Write $`\epsilon_q=1-m_q`$. As $`q\to\infty`$,
```math
 \lambda_q\to b,\qquad A_q=A+O(\epsilon_q),\qquad
               \epsilon_q\asymp \exp(-2A q).                          \tag{6}
```
In fact $`K_q\ge e q`$ by (5), so $`m_q\to1`$. The incomplete integral has bounded derivative there. The formula
```math
  K_q=\int_0^\infty(1+\epsilon_q\sinh^2 t)^{-1/2}\,dt
         =\tfrac12\log(1/\epsilon_q)+O(1)
```
follows by integrating first to $`\tfrac12\log(1/\epsilon_q)`$, where replacing the integrand by one has bounded integrated cost, then using exponential decay. This first gives exponential decay in q, then (6) since $`q\epsilon_q`$ is bounded.

Both the lifted map and its inverse are Lipschitz uniformly in q. Indeed $`d\phi/dv=\operatorname{dn}(v\mid m_q)`$ and $`d\theta/d\phi=b/(1-e^2\cos^2\phi)`$. The logarithmic derivative of dn is bounded in absolute value by one by the Jacobi identities, and its period $`2K_q`$ leaves just the bounded shift $`-2A_q`$ in the derivative ratio. Moreover all normal increments of the prescribed chords stay away from 0 and $`2\pi`$ by their normal components, bounded below by a positive constant.

We need a uniform calibration. For $`x\le y\le x+2\pi`$ let $`D(x,y)=|X(y)-X(x)|`$ and choose a primitive U of the prescribed incoming tangential component times the speed of X (both at the terminal angle). Then
```math
    D(x,y)-U(y)+U(x)\le c_q-c_0|y-\mathcal T_q(x)|^2, \qquad c_0>0,  \tag{7}
```
where $`c_q`$ is the constant value at $`y=\mathcal T_q(x)`$. For fixed y, $`D_y`$ strictly increases in x on $`(y-2\pi,y)`$: the tangents have opposite nonzero projections perpendicular to the chord, so $`D_{xy}>0`$. The y derivative of the left side is $`D_y(x,y)-D_y(\mathcal T_q^{-1}(y),y)`$, positive before the indicated maximum and negative after. At the maximum the x derivative vanishes by reflection, proving constancy. Near the maximum the mixed derivative is uniformly bounded below by separation from the diagonal, and the inverse has uniform lower Lipschitz bound. Thus the derivative has size at least a constant times $`|y-\mathcal T_q(x)|`$ there. Integration, then monotonicity outside that neighborhood and bounded increments, give (7), including the endpoints. Since U has periodic derivative, its total change for the prescribed winding is fixed. Consequently (5) gives precisely the maximizing family, and a polygon on E with deficit D from the maximum has
```math
             \sum_i |\theta_{i+1}-\mathcal T_q(\theta_i)|^2
                                       \le D/c_0 .                    \tag{8}
```

**Contact test.** Let a maximizing polygon for B have outward normal angles $`\theta_i`$ and unit edge vectors $`w_i`$ from vertex i to vertex $`i+1`$. It is interior in the increment constraints. Indeed an increment 0 or $`2\pi`$ adjacent to an interior increment allows separating the repeated vertex to increase the two-edge sum strictly by the triangle inequality, and increments all at the endpoints give zero perimeter. Stationarity therefore gives $`w_{i-1}-w_i=\alpha_i n_{\theta_i}`$ with $`\alpha_i>0`$ by strict convexity. Reuse the normal angles on E and project the new chords onto the old directions. With $`\delta_q=L_q(E)-L_q(B)`$ we get
```math
   \delta_q\ \ge\
   L_q(E)-\sum_i |X(\theta_{i+1})-X(\theta_i)|
                        +\sum_i \alpha_i d(\theta_i)\ \ge\ 0 .        \tag{9}
```
In particular the first term is a deficit to which (8) applies. For $`\delta_q`$ sufficiently small the weights $`\alpha_i`$ are uniformly bounded below: by (8) the chords of E have lengths and normal components bounded away from zero. Each projection loss is at most $`\delta_q`$, so its new unit direction differs from $`w_i`$ by at most $`C\sqrt{\delta_q}`$. This proves the bound on $`\alpha_i`$ and gives $`d(\theta_i)\le C\delta_q`$. Conversely on **any** prescribed polygon of (5), with normal angles $`x_i`$, reuse its normals on B and project onto the E directions. This gives
```math
                   0\le\delta_q\le 2\sum_i d(x_i).                    \tag{10}
```

### 3. Following a segment without knowing the phase

Project the normal circle modulo $`\pi`$. Use coordinate t with
```math
      \cos\phi=\tanh t,\qquad \sin\phi=-\operatorname{sech}t,\qquad
      x(t)=\arg(b\tanh t,-\operatorname{sech}t)\in(-\pi,0).
```
It parametrizes all projective angles except the major tip. In this coordinate the normalized projective clock is
```math
      Y_q(t)=\frac1{2A_q}\int_0^t\frac{dy}{\sqrt{1+\epsilon_q\sinh^2y}} .
                                                                         \tag{11}
```
Indeed $`v=2A_qY_q(t)`$ in (5) on $`-K_q<v<K_q`$. The range of $`Y_q`$ is $`(-q/2,q/2)`$; modulo q the step of (5) subtracts 1. Thus the projective vertex positions of any prescribed polygon are the solutions of
```math
                        Y_q(t)\equiv a_q\pmod1                        \tag{12}
```
for some phase $`a_q\in\mathbb R/\mathbb Z`$, allowing the missing tip if the endpoints occur. Its full normal angles lift these positions to one of the two copies.

Choose a small constant $`\sigma>0`$, depending only on E, with $`2\sigma<A/2`$. Below, a band of index j means
```math
                 I_j=[\sigma j,3\sigma j/2].
```
Only sufficiently large j and $`q\ge j`$ are used. On $`0\le t\le2\sigma j`$, (6),(11) give positive uniform lower and upper bounds for $`Y_q'`$. Thus there are between $`c j`$ and $`Cj`$ positions in each band, separated in t within each label by a positive uniform constant.

For tables in (1) and each sufficiently large q, we may choose a phase $`a_q`$ so that on **every** band $`I_j`$ with $`j\le q`$, each solution there has a full lift $`x_i`$ satisfying
```math
                      0\le d(x_i)\le C\exp(Cj-H/2).                  \tag{13}
```
We only need this when H is large. In particular there is no loss proportional to q in the exponent when $`q\gg j`$.

To see this, take the maximizing polygon of B in (9) and consider the lifted sequence $`y_i=\theta_i-i\pi`$. Its total change is $`-\pi`$. Its steps have magnitude at most $`\pi-c`$ for a fixed $`c>0`$, by (8) and separation for (5). Consequently some vertex is at distance at least $`c/3`$ from $`\pi\mathbb Z`$; otherwise all $`y_i`$ would stay in the same component of that neighborhood. Start a prescribed E orbit at this vertex. Its projective starting t and clock value are uniformly bounded. Each position of (12) in $`I_j`$ is reached within $`Cj`$ steps in one of the two directions; the lifted angles of the true polygon on E and the reused normals from B differ there by at most $`C\exp(Cj-H/2)`$ by (8) and the uniform Lipschitz bounds, iterating also backwards. Now use (9) and the uniform derivative bound on d from (1). This proves (13).

### 4. How many positions can coincide?

We must retain many distinct nodes in (13) for **arbitrary choices** of the phases. A bound of one intersection per pair of labels is not enough: there may be far more labels than positions per label in a band.

**Lemma 1.** There are constants $`j_*,D_*,B_*,c_*>0`$ depending only on E with the following property. For $`j\ge j_*`$ use k distinct labels $`q\ge j`$, spaced at least $`B_*`$ apart, and choose arbitrary phases. If $`q_{\max}`$ is the largest of these labels, at least $`c_* j k`$ of the resulting positions in $`I_j`$ can be kept pairwise separated in t by at least $`\exp(-D_* q_{\max})`$. For $`k=1`$ the separation is bounded below by an absolute positive constant depending only on E.

*Proof.* For $`q<r`$ among these labels and $`B_*`$ sufficiently large, $`\epsilon_r\le\epsilon_q/2`$ by (6). Uniformly on $`I_j`$,
```math
            |Y_r(t)-Y_q(t)|\asymp \exp(-2A q+2t).                   \tag{14}
```
Indeed the two integrands in (11) differ by between positive constant multiples of $`\epsilon_q\sinh^2 y`$ there and on $`0\le y\le t`$, by the mean value theorem and uniform smallness of $`\epsilon_q\sinh^2 t`$. Their integrated difference has size $`\epsilon_q\exp(2t)`$. The change from the prefactors costs only $`O(t\epsilon_q)`$ by (6), absorbed for large j. These constants are uniform as the required spacing is increased.

Call a position t of the smaller label q lost if some larger label r has a position in that band at distance below $`\exp(-D_* q_{\max})`$ from t. Choose $`D_*>2A+1`$. Since the clock derivative is bounded, (14) shows for each such loss that the phase distance on the unit circle is
```math
              \operatorname{dist}(a_q,a_r)\asymp\exp(-2A q+2t).      \tag{15}
```
The right side is small and the allowed displacement is negligible relative to it. In particular the two phases are distinct.

Use two nested dyadic partitions of the unit circle into half-open arcs, one based at 0, one shifted by $`1/3`$. For phases at a small distance z, some dyadic arc in one of these partitions contains both and has length at most $`6z`$: take a length strictly above $`3z`$ and at most $`6z`$, so boundaries of the two partitions at that level are separated by at least one third of the length. In the chosen partition use the smallest common arc, of length between z and $`6z`$. Its two children both contain phases, so it is a branching node of the tree of occupied arcs. There are at most $`k-1`$ branching nodes in each partition, by stopping at a depth separating all **distinct** phase values.

Charge each lost position to one such branching node, choosing just one witness r. A node of length L can receive charges only when
```math
                         |2Aq-2t+\log L|\le C .                      \tag{16}
```
Since t ranges over an interval of length $`\sigma j/2`$, there are at most $`C(1+j/B_*)`$ possible smaller labels q per node. For a fixed q, (16) confines t to an interval of bounded length, hence $`O(1)`$ possibilities by spacing within that label. The total lost is at most $`C k(1+j/B_*)`$. Choose $`B_*`$ large, then $`j_*`$ large, so this is less than half the initial lower bound. All surviving positions are separated as claimed, including within a label. $`\square`$

The two trees count positions rather than pairs. In particular a larger label can account for many lost pairs at the same position without forcing a corresponding loss of distinct nodes.

### 5. From the selected nodes to the whole analytic table

Let $`T=\min(T_0,\sup\mathcal Q)`$, so $`S(T)=J`$, $`T J\le H`$, and $`T\le\sqrt H`$ since $`n(j)\ge1`$ up to T. It suffices to prove the upper estimate for T sufficiently large: if T is bounded then either $`\mathcal Q`$ has bounded labels, or $`T_0`$ is bounded. In the latter case H is bounded too, since
```math
          H<(T_0+1)S(T_0+1)\le(T_0+1)^2\sqrt H .
```

Fix a large integer $`B_1`$, to be chosen in terms of E and the strip, at least $`B_*+2`$. Use dyadic integers j from a sufficiently large fixed power of two $`j_0\ge j_*`$ through $`T/B_1`$. Take
```math
              k_j=\max(1,\lfloor n(j)/B_1\rfloor)
```
labels at least j in each band. For $`k_j\ge2`$ choose them from the first $`n(j)`$ with consecutive spacing at least $`B_*`$ by taking every $`B_1`$-th. For $`k_j=1`$ take the first one. With $`Q_j`$ the largest label chosen there, we have
```math
                    k_j Q_j\le H/B_1\qquad(k_j\ge2).                   \tag{17}
```
There is no such restriction when only one label is used.

Apply Lemma 1 and (13) in each band. The total number retained is between $`c_{B_1} J`$ and $`C J`$ for large T, where C is independent of $`B_1`$. Here are details of the count. For nonincreasing n the sum of $`j n(j)`$ over the chosen dyadic indices is at most $`2S(T)`$ by charging to $`(j/2,j]`$. It bounds the sum of n from $`j_0`$ to $`\lfloor T/B_1\rfloor`$ from above by charging each block $`[j,2j)`$ to j. This last partial sum is at least a fixed positive fraction of J for fixed $`B_1`$: the sum starting at one is at least $`\lfloor T/B_1\rfloor J/T`$, and discarding the initial $`j_0-1`$ terms costs at most $`(j_0-1)(n(j_0)+j_0)`$ since each erased label can reduce n by at most one. The additive bounded cost is negligible for large T, and $`n(j_0)`$ itself is counted. Finally $`k_j\ge n(j)/(2B_1)`$.

Use one of the two full lifts near 0 or $`\pi`$ containing at least half the retained positions. Use a real angle interval around that tip by periodicity. Denote the resulting nodes by $`x_i`$, $`1\le i\le m`$. By choosing $`j_0`$ large they lie within any fixed small radius of the tip. In particular use radius $`r/8`$, where $`0<r<\min(1,R/2)`$ is fixed. By (13) and $`T\le\sqrt H`$, for H sufficiently large,
```math
                           d(x_i)\le\exp(-H/3).                      \tag{18}
```

We estimate the interpolation products. In the chosen lift $`|x'(t)|\asymp\exp(-t)`$ for positive t. Pairs with t separation at least a fixed small $`\tau>0`$ therefore have angular separation at least $`c\exp(-2\sigma T/B_1)`$. Choose $`\tau`$ less than half the within-label separation and smaller than the gaps between chosen bands. For each fixed node there are at most $`k_j-1`$ nearer neighbors in its band, each with angular separation at least $`c\exp(-2\sigma T/B_1-D_*Q_j)`$ by Lemma 1. Hence (17) gives
```math
       -\log\prod_{l\ne i}|x_i-x_l|
          \le C\left(m(1+T/B_1)+H/B_1\right)\le C' H/B_1                 \tag{19}
```
for $`T\ge B_1`$. The constants are independent of $`B_1`$. In particular a single extremely large q costs nothing through $`Q_j`$.

On the complex disk of radius $`r/8`$ about this tip interpolate d at the m nodes. Each Lagrange numerator is bounded by one, so (18),(19) bound the polynomial by $`m\exp(-H/3+C'H/B_1)`$. The error integral on the circle of radius r has bound $`C M(2/7)^m`$: each factor of its product quotient is at most $`(r/4)/(7r/8)`$. Choose $`B_1`$ sufficiently large. Since $`m\ge c_{B_1} J`$, $`m\le C J`$ and $`J\le H`$, this gives $`C\exp(-cJ)`$ on the inner disk. A finite chain of disks in the strip propagates the bound, with changed constants, to the whole real circle. For example use three circles at radii $`r/8,r/4,r`$ and move centers by at most $`r/8`$ at each step. This proves the upper estimate.

### 6. Tables hidden from the measurements

For each q choose phase zero in (12). Representatives in the projective clock have indices $`i=-(q-1)/2,\ldots,(q-1)/2`$ with $`Y_q(t_{q,i})=i`$. Put
```math
     x_{q,i}=x(t_{q,i}),\qquad x_{\infty,i}=x(2 A i).
```
Use distance modulo $`\pi`$. There are constants $`c,C>0`$ with
```math
 \operatorname{dist}(x_{q,i},0)\le C\exp(-c|i|),\qquad
 \operatorname{dist}(x_{q,i},x_{\infty,i})\le C\exp(-c q).            \tag{20}
```
For the first estimate use $`|t_{q,i}|\ge 2A_q |i|`$ from (11). For the second, indices $`|i|\ge c_1 q`$ for any fixed $`c_1>0`$ already have both positions exponentially close to 0 modulo $`\pi`$. Choose $`c_1`$ so small that the remaining $`|2Ai|`$ are at most $`A q/4`$. On that range, by (6),(11),
```math
         Y_q(2Ai)=i+O(\epsilon_q(q+\exp(A q/2))) .
```
The derivative stays bounded below even on a unit enlargement for large q, which gives the second estimate after inversion. Finitely many small q change only C.

Use the following multiset of projective zeros.

* For every integer i with $`j=2|i|+1\le T_0`$ and $`n(j)>0`$, include $`x_{q,i}`$ for the first $`n(j)`$ labels $`q\ge j`$, and $`x_{\infty,i}`$ with multiplicity $`D_0 n(j)`$.
* Always include 0. If there are any labels larger than $`T_0`$, add 0 with multiplicity $`\lceil D_0H/T_0\rceil`$.

Here $`D_0`$ is a large fixed integer. The size m counted with multiplicity is at most $`C J`$: indeed $`H<(T_0+1)S(T_0+1)\le4T_0 J`$. Set
```math
       d(x)=c_0\prod_{\alpha\ \mathrm{in\ the\ multiset}}
                         [\rho\sin^2(x-\alpha)],\qquad h_B=h_E-d .    \tag{21}
```
Choose $`\rho>0`$ small so each factor is bounded by $`1/2`$ in the prescribed strip. Take $`c_0>0`$ small depending only on the fixed class. By Cauchy estimates $`h_B+h_B''>0`$, so this defines a table contained in E, also in any prescribed fixed real $`C^r`$ neighborhood by reducing $`c_0`$. The zeros at 0 give the same diameter. The phase positions occur symmetrically, since $`x(-t)=-x(t)`$ modulo $`\pi`$, so the table has both reflection axes.

We verify (1). In (10) use precisely the chosen phase-zero polygon. For $`j=2|i|+1\le T_0`$, the corresponding d value is either zero or $`q>H/(n(j)+1)`$ by (2). In the latter case (20) and a sufficiently small $`\rho`$ make the block at $`x_{\infty,i}`$ cost at most
```math
                   \exp(-c q D_0 n(j)).
```
This is at most $`\exp(-2H-q)`$ for large fixed $`D_0`$, since $`q n(j)>H/2`$. For $`j>T_0`$ the block at 0 costs at most $`\exp(-c |i| D_0 H/T_0)`$ by (20). Since $`|i|\ge T_0/2`$ and $`T_0\le H`$, this is at most $`\exp(-2H-|i|)`$ for large fixed $`D_0`$. These bounds sum to at most $`C c_0\exp(-2H)`$ including the factor $`c_0`$ in (21) and the factor 2 in (10). Reduce $`c_0`$ if needed.

Finally the circle mean of d is at least $`c_0(\rho/4)^m`$ by the logarithmic mean of $`\sin^2`$ and Jensen. This mean is also a lower bound on distance modulo Euclidean motions: the mean support is unchanged by any such motion. This proves the lower estimate in (3). Notice that the construction does not know the maximizing phases of B; (10) avoids needing them.

### 7. Consequences and the regularity threshold

**Exact data.** For a fixed finite set and sufficiently large H, $`n(j)`$ counts all labels at least j and $`T_0`$ reaches the last label. Thus $`J=\sum q`$. For the lower bound one can omit all limiting zeros and use only the $`x_{q,i}`$ and 0 in (21); (10) gives zero losses. For infinitely many exact readings take increasing finite subsets in the upper bound.

**The rates.** A convenient equivalent formula from monotonicity is
```math
          J\ \le\ \sup_{t\ge1,\ t\in\mathbb N}
                         \min\{S(t),H/t\}\ \le\ 2J .                  \tag{22}
```
Indeed take $`t=T_0`$ for the lower bound, and for $`t>T_0`$ use $`H/t\le H/(T_0+1)<S(T_0+1)\le2J`$.

For the consecutive odd labels set $`m_0=\min(N,\sqrt H)`$. Then $`S(t)\le\min(N^2,t m_0)`$, and $`n(j)\ge c m_0`$ for $`j\le c m_0`$ by taking a sufficiently small fixed fraction of the labels through $`m_0`$. Bounded cases change only constants. Apply (22) with t of order $`\min(m_0,\sqrt{H/m_0})`$, taking a small fixed fraction for the lower bound. This proves (4) and gives the same result with no cutoff by omitting the $`N^2`$ restriction. For powers of three, $`n(j)\le C\log(2+H)`$, since the labels after the first must not exceed H. For $`j\le\sqrt H`$ all labels from $`\sqrt H`$ through $`H^{3/4}`$ fit simultaneously in (2) for large H, giving $`n(j)\ge c\log H`$. Now use $`t`$ of order $`\sqrt{H/\log(2+H)}`$. The single-label claim follows at once from $`S(t)=\min(t,q)`$. This proves Corollary B.

**Quasianalyticity.** Under containment any exact reading forces coincidence of supports at the q distinct normal angles of some prescribed E polygon, by (8),(9) and strict positivity of the turns. Distinctness follows from (5) since the winding is primitive. Infinitely many labels therefore give infinitely many zeros of d on the circle. At an accumulation point every derivative vanishes, by repeated Rolle. This proves uniqueness in any class in which a flat germ forces the function to vanish on the connected circle.

**Gevrey obstruction.** The union of the chosen phase-zero positions $`x_{q,i}`$ over **all** odd q has countable closure on the projective circle. Indeed a sequence with unbounded q has, after extraction, either a fixed i, giving limit $`x_{\infty,i}`$ by (20), or $`|i|\to\infty`$, giving the major tip. Take a nonempty open arc disjoint from this closure and 0, also avoiding both after reflection. A sufficiently small nonnegative smooth function supported there, symmetrized under the reflections and lifted with period $`\pi`$, can serve as d in place of (21). Then (10) gives zero for every q. The table differs on an open arc but agrees on others, so is not an ellipse.

For a prescribed order $`\sigma_G>1`$ use a product of shifted and reflected copies of $`f(x)=\exp(-x^{-a})`$ for $`x>0`$, zero otherwise, with $`a=1/(\sigma_G-1)`$. This supplies a compact bump on any interval. Indeed on disks of radius $`c_a x`$ about $`x>0`$, for small fixed $`c_a`$, its modulus is at most $`\exp(-x^{-a}/2)`$ by the local complex power. Cauchy's estimate and maximizing $`x^{-n}\exp(-x^{-a}/2)`$ give $`|f^{(n)}|\le C^{n+1}(n!)^{1+1/a}`$, and flatness at zero follows from the same estimate before maximizing. Products preserve this bound up to C by Leibniz. One may vary amplitudes or use disjoint subarcs. This proves Proposition C. $`\square`$
