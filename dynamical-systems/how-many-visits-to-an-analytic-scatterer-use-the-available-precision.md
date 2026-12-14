# How many visits to an analytic scatterer use the available precision?
## A uniform exponent, including the double-logarithmic transition

*Research draft. Proposed proof; not externally reviewed or formalized.*

> **导读**　平面散射台球，两座障碍已知，第三座的形状未知。每次只读一条周期轨道的周长，绝对误差不超过 $`e^{-H}`$。要把形状也恢复到 $`e^{-cH}`$ 的精度，每条轨道允许撞未知障碍几次就够？
>
> 在线性数量的读数下，临界值是 $`\log_2\log H+O(1)`$。少掉趋于无穷多次，读再多条也不够。证明给出对访问次数一致的上下界。下界用两侧同时展开的行程树。上界的主要困难是两个相近反射点的贡献可能抵消：解析函数的局部增长阶很大时，我们把这两个贡献化成相差一个指数因子的两份幂级数，再用连续整数上的多项式插值分离。另一个关键是一次合并所有前缀，避免每增加一次访问就损失固定比例的精度。

### 1. Model and theorem

We use:
- [V, One visit or two: the precision of a static billiard measurement](one-visit-or-two-the-precision-of-a-static-billiard-measurement.md);
- [T, Three visits to an unknown analytic scatterer](three-visits-to-an-unknown-analytic-scatterer.md);
- [M, The precision of finitely many visits to an analytic scatterer](the-precision-of-finitely-many-visits-to-an-analytic-scatterer.md).

The first two obstacles are fixed disjoint compact planar convex bodies, with real analytic boundaries of positive curvature. The third obstacle D satisfies the same regularity and lies in a fixed compact subset of the open region on no line meeting both known bodies, on a prescribed side of their line of closest points. Its support function h is holomorphic and bounded by a fixed constant on a fixed strip about the real axis, and $`h+h''`$ on the real circle exceeds or equals a fixed positive constant. For lower bounds assume one admissible body with strict margins, including the placement condition.

As in [M], let $`\mathcal W_s`$ comprise all cyclic words on the three labels, successive letters distinct including the join, with at most s visits to label 3. Repetitions count in full in the perimeter and in the number of visits. Let $`\mathcal U_s`$ be the subcollection of concatenations of one to s blocks $`w_j=3(12)^{j-1}1`$, $`j\ge1`$. For either collection let $`\mathcal E(\mathcal V;N,H)`$ be the infimum over lists of at most N words in it of the worst Hausdorff distance between two admissible bodies with perimeters differing by at most $`e^{-H}`$ at each listed word. These are lists chosen in advance. Either budget may be infinite.

**Theorem 1.** Uniformly in all integers $`s\ge1`$, $`H\ge1`$, with

```math
T_*=\min\left(N,\ (H+\log s)^{1-2^{-s}}\right)
```

finite and sufficiently large,

```math
e^{-C T_*}\le\mathcal E(\mathcal W_s;N,H)
       \le\mathcal E(\mathcal U_s;N,H)\le e^{-c T_*}.                \tag{1}
```

All constants depend only on the fixed data. If one uses $`H`$ alone instead of $`H+\log s`$ for the upper bound, the list can have all its words of length $`O(\sqrt H)`$. Here word length counts collisions; the perimeters obey the same bound.

In particular, for $`H\to\infty,\ N\gtrsim H`$, to guarantee an error $`e^{-cH}`$ for some $`c>0`$ one needs and suffices to have

```math
s\ge\log_2\log H-O(1).
```

Indeed $`H^{-2^{-s}}=\exp(-2^{-s}\log H)`$. The logarithmic addition in (1) matters only for very large s; one can then exploit repetitions under the **absolute** error convention. The bounded-s power in (1) is from [M], with constants there depending on s. No identification of three unknown bodies is intended. Logarithms without subscript are natural; constants in estimates may change from line to line.

### 2. Two lower bounds

For finite N, center at a strict member. Perturb its support function by $`\sum_{j=0}^N a_j\cos(j\theta)`$, with coefficients on a Euclidean sphere of radius $`e^{-C(N+1)}`$, C large fixed. The strip norm and the real derivatives through order two are small, so all these perturbations are allowed, as in [V, §6]. The N perimeters vary continuously by minimization of the polygon length over the corresponding bodies. The classical Borsuk–Ulam theorem gives antipodal parameters with identical readings; by orthogonality their support functions have sup distance at least $`c e^{-C(N+1)}`$, which is also a lower bound on Hausdorff distance. This part uses a fixed list.

For finite H we bound all words at once. Set $`T_0=\lceil H+\log(2s)\rceil`$. Consider doubly infinite periodic itineraries marked at a visit to 3, obtained from $`\mathcal W_s`$. For two such itineraries let d be the common two-sided radius about time zero, that is, the largest integer with agreement throughout $`[-d,d]`$, possibly infinite. Use the kernel $`K=\min(T_0,1+d)`$. We claim that every finitely supported probability on these marked itineraries has energy

```math
\mathbb E K\ge c T_0^{1/2^s}             \tag{2}
```

for two independent draws.

Here are the details of the tree estimate. At the marked visit expose the first letter on either side, with at most four choices. Each gap between 3's consists of a positive number of alternating letters. Maintain the connected segment of revealed full gaps containing the marked visit, and the first letter of the next gap in each outward direction. While not finished, reveal the shorter of the two next gaps, breaking ties to the left; they can also be the same gap of the cyclic word. Record its length j in alternating letters, the side, whether this closes the cycle and, if not, the new first letter. At given j this gives at most a constant number of children. Closing determines the itinerary completely, and every path closes within s steps. For two samples at any common node before closing, the radius of agreement is at least the smaller of their next j's, since the outward letters alternate and the two starting letters are fixed. This assertion does not require sorting nonadjacent gaps.

With at most r steps left after the initial two letters, the energy conditional on a node is at least $`c_1 T_0^{1/2^r}`$. At a closed node it is $`T_0`$. For the induction take a median h of $`\min(j,T_0)`$. The energy is at least $`h/4`$. If $`h<T_0`$, at least half the mass is on at most $`C h`$ children, so by conditioning on equal children the energy is also at least $`c_1 T_0^{1/2^{r-1}}/(4 C h)`$. The geometric mean proves the assertion with the same sufficiently small $`c_1`$ at every step. Initial splitting costs a factor at most four, giving (2).

Select marked itineraries greedily until the sum of their kernels against every marked itinerary is at least $`C_0 T_0`$, adding one with smaller potential if available. After q additions the ordered energy sum is at most $`(2C_0+1)qT_0`$, including the diagonal, so (2) forces termination within $`C T_0^{1-2^{-s}}`$ additions. At the reference body take their normal angles $`\theta_j`$. By exponential coding [V, §6] two marked angles are within $`C e^{-c d}`$. Thus, with a sufficiently large fixed denominator B, the nonnegative support increment

```math
u(\theta)=\epsilon_0\prod_{j=1}^q
                    \frac{1-\cos(\theta-\theta_j)}{B}
```

is at most $`\epsilon_0 e^{-c C_0 T_0}`$ at every visit in question. By [V, (20)–(22)] it preserves the class for fixed small $`\epsilon_0`$, has maximum at least $`\epsilon_0 e^{-Cq}`$, and changes each perimeter by at most twice the sum of these increments at its visits. Large $`C_0`$ proves the lower bound due to noise. In particular that bound alone holds also for adaptive choice of words.

### 3. Scales for the upper bound

Use a large real parameter E. We will prove that for

```math
4\le s\le\lfloor\log_2\log E\rfloor
```

at most $`C E^{1-2^{-s}}`$ readings, with at most s visits and $`O(\sqrt E)`$ letters apiece, suffice for Hausdorff error $`e^{-c E^{1-2^{-s}}}`$ if the perimeter discrepancies are at most $`e^{-C E}`$. Write $`u=\widetilde h-h`$ for the support difference of the compared bodies, and $`\mu=e^{-\lambda}\in(0,1)`$ for the contracting multiplier of the closest orbit of the known pair per two collisions. Let $`\theta_*`$ be the minimizing angle on the first unknown body for the free arm f in [T, §2]. Set

```math
L_i=B_0(i+1)^{12} E^{\,2^{i-1}/2^s}\quad(1\le i\le s-2),
       \qquad \delta_i=\frac{1}{100(i+1)^2}.                         \tag{3}
```

Here $`B_0`$ is a sufficiently large fixed constant. We use stages in **decreasing** i, maintaining

```math
\sup_{|z|\le\mu^{4L_i}}|u(\theta_*+z)|\le e^{-a_i E},
              \qquad a_i=(1-6\delta_i)a_{i+1}.                      \tag{4}
```

At $`i=s-2`$ use instead a fixed $`0<a_{s-2}<1`$. This start follows from [M, (2)] for three visits, taking its integer M equal to $`\lfloor E^{1/8}\rfloor`$; $`4L_{s-2}`$ is sufficiently large, the list has $`O(E^{7/8})`$ words and its largest index is $`O(\sqrt E)`$. For every i the $`a_i`$ are bounded below by a fixed positive constant.

At stage $`i\le s-3`$ abbreviate $`L=L_i,\ \delta=\delta_i`$. Choose

```math
R=\lceil K_1 E^{1/4}\delta^{-1/4}\rceil              \tag{5}
```

with $`K_1`$ large fixed. The order of constants will be given below. Use the cyclic gaps

```math
B\xrightarrow{m} A\xrightarrow{k_{i+1}} C_{i+1}
          \longrightarrow\cdots\xrightarrow{k_{s-2}} C_{s-2}
          \xrightarrow{q} C_{s-1}\xrightarrow{p} B,                 \tag{6}
```

where the arrow of length j denotes the alternating string in $`w_j`$. Thus the number of visits is $`s-i+1`$. The choices before q are called prefixes:

```math
\begin{split}
    &L\le m\le2L,\qquad 8L_j\le k_j\le9L_j\quad(i<j\le s-2),\\
    &q\in[R,2R]\cup\{K R,(K+1)R,(K+2)R\},\\
    &\lceil R\log E\rceil\le p\le\lceil 2\sqrt E\rceil .
 \end{split}                                                        \tag{7}
```

K is a large fixed integer. All indices are integers. Use a sufficiently large **fixed** spacing for m and the $`k_j`$, and for the main q in $`[R,2R]`$. Keep all such prefix choices except that the last range $`k_{s-2}`$ is thinned. If U is the total number of prefixes, arrange

```math
K_2 R/(\delta L)\le U\le 2K_2 R/(\delta L),        \tag{8}
```

where $`K_2`$ is a large fixed constant.

To check feasibility, each full range has at least $`c L_j`$ choices. Multiplying their bare E powers gives exactly $`E^{1/4-2^{i-1}/2^s}`$. The extra factors in (3) suffice for (8), taking $`B_0`$ large after $`K_1,K_2`$. Omitting the last range gives only $`E^{1/8-2^{i-1}/2^s+o(1)}`$ prefixes since $`s=O(\log\log E)`$, allowing rounding by taking the same initial subrange at every last branch. The list size at this stage is at most

```math
C U R\sqrt E\le C E\,\delta^{-3/2}/L.
```

Its sum over i is $`O(E^{1-2^{-s}})`$. Each word has $`O(\sqrt E)`$ letters since the sum of all prefix lengths is $`O(L_{s-2})=E^{1/8+o(1)}`$ and $`R=E^{1/4+o(1)}`$. Uniformly,

```math
L\le E^{1/16+o(1)},\qquad L_{i+1}\le E^{1/8+o(1)},\qquad
                         \delta=E^{-o(1)} .
```

At this stage suppose u is not identically zero, and put

```math
A_*=-\log\sup_{|z|\le\mu^{4L}}|u(\theta_*+z)|.
```

Assume for a contradiction $`A_*<(1-6\delta)a_{i+1}E`$. By the chord from the preceding disk (4) to a fixed outer circle,

```math
c E L/L_{i+1}\le A_*<E,\qquad A_*\ge E^{\,15/16-o(1)}.
```

The chord from the current disk to that outer circle gives $`|u|\le e^{-c A_*}`$ on $`|z|\le\mu^{L/2}`$ about $`\theta_*`$. Take

```math
P=\lfloor\eta\sqrt{\delta A_*}\rfloor,\qquad
    P\gg R\log E,\qquad R^2 P\ge c\eta K_1^2 A_* .                    \tag{9}
```

Here $`\eta>0`$ is sufficiently small and fixed. We use only samples $`P\le p\le2P`$, already on the list; no choices of words depend on the table or its responses. Our intermediate target is to recover the stronger exponent $`(1+2\delta)A_*`$ at every final A center.

### 4. Uniform geometry at two contacts

We record the precise modifications of [M, Lemmas 2–3] needed when the number of visits grows. All angles and contact weights refer to the first table. Let $`a,b_0`$ be the angles at A and B with $`p=q=\infty`$, and use relative angles $`x,y`$ there. Put

```math
\alpha=\mu^m,\qquad \sigma=\sum_{j=i+1}^{s-2}k_j .
```

Let $`X_q,Y_q`$ denote x,y at $`p=\infty`$. With a common $`\beta\asymp\alpha>0`$, we have

```math
\begin{split}
       |X_q|&=D_{\rm pre}\mu^{q+\sigma}(1+o(1)),\qquad
                   |\log D_{\rm pre}|=O(s+1),\\
       |Y_q|&=\beta |X_q|(1+O(|X_q|/\alpha)),\\
       x&=g_q(y),\quad g_q(Y_q)=X_q,\quad
        c\alpha\le|g_q'|\le C\alpha,\qquad
                            \|g_q-g_\infty\|\le C\mu^q,\\
       y_{qp}&=Y_q+d_q\mu^p+O(p\mu^{2p}),\qquad c\le|d_q|\le C .
 \end{split}                                                        \tag{10}
```

Here the last line concerns actual samples, $`d_q`$ is independent of p, the maps are analytic on a fixed disk, and $`D_{\rm pre}`$ does not depend on q. Both a and $`b_0`$ are within $`C\mu^{k_{i+1}}`$ of $`\theta_m=\theta_*+c_D\mu^m+O(m\mu^{2m})`$, $`c\le|c_D|\le C`$. On the sampled words all C contacts are within $`C\mu^{k_{i+1}}`$ of $`\theta_*`$.

Here and for merging, start with the symmetric edge value [T, §2],

```math
V_j(z,z')= f(z)+f(z')-\mu^j b(z)b(z')+O(j\mu^{2j}).
```

The functions and the analytic estimate, including derivatives on smaller sets, are those of [M, (7)]. In particular $`|\nabla f|=1`$, $`b\ne0,\ db\ne0,\ db(\nabla f)=0`$. At the minimizing angle $`\theta_*`$, the derivative of b along the boundary is therefore uniformly nonzero. The analytic systems for the normal angles have a uniform implicit inverse: use the maximum norm, since every row involves only the vertex and its two neighbors, the uncoupled diagonal of second derivatives is uniformly positive and the perturbation has norm $`O(\mu^L)`$. Equivalently apply the contraction principle using the uncoupled inverse on a small polydisk. At real indices the resulting polygon is the minimizing polygon by convexity and the inward sign of each gradient. This also gives proximity to the decoupled angles without a factor depending on the number of vertices.

For clarity about the leading factors, attach one gap j from the current last vertex to a fresh isolated vertex. The old endpoint receives forcing $`\mu^j`$ times a coefficient bounded above and away from zero, with error $`O(j\mu^{2j})`$. The inverse entry from that endpoint to A in the old path matrix equals up to sign the product of the mixed entries along the path times the complementary end determinants divided by the full determinant. Each traversed mixed entry is comparable in modulus to the corresponding $`\mu^k`$, by the product term above; all eigenvalues stay in a fixed positive interval. Thus with $`\sigma'`$ the sum of the already attached gaps **after m**, the absolute shift of the A angle is

```math
D'\mu^{j+\sigma'}+O(j\mu^{2j}),
                            \qquad |\log D'|\le C(r+1),              \tag{11}
```

where r is the number of attached gaps and $`D'`$ depends only on the old path, not j. This uses the actual mixed entries, not a product of asymptotic approximations. The remainder is uniform by the maximum-norm argument. For consecutive k ranges in (7) the ratio of later to earlier lengths exceeds six, since $`E^{1/2^s}\ge e`$; q is much larger still. Thus the error in (11) is uniformly small compared to its main term even when the first gaps are fixed: $`j-\sigma'\ge j/2`$, j grows at least geometrically in r from a large fixed lower bound. The same estimates make later shifts negligible in sibling comparisons, with a fixed large spacing. In particular the first line of (10) follows.

While $`p=\infty`$ the B equation involves only A and B, giving the second line of (10). Use the free endpoint-gradient parameter of [T, (4)] for p; the derivative of y in it at zero has modulus uniformly bounded above and below by diagonal dominance and the nonzero endpoint forcing. Analytic inversion gives $`g_q`$, the comparison with infinity and the last line of (10). At $`q=\infty`$ the response of x to y is, up to sign, the mixed entry on the m edge times the appropriate diagonal inverse entry with B fixed. After division by $`\alpha`$ it is uniformly bounded and bounded away from zero at zero. Cauchy and $`q\gg m`$ give the claimed complex estimates.

Let $`Z(t)=h(t)n(t)+h'(t)n'(t)`$ be the support parametrization, $`n(t)=(\cos t,\sin t)`$. At a real reflecting vertex the two unit directions have equal normal component. Hence the ratio of the two length-gradient magnitudes at A and B is

```math
W(x,y)=\frac{C_m(a+x,b_0+y)}{C_m(b_0+y,a+x)},\qquad
   C_m(t,z)=-\nabla_1 V_m(Z(t),Z(z))\cdot n(t).
```

It and its reciprocal are uniformly bounded and analytic. As in [M, Lemma 3],

```math
\alpha^{-1}(\partial_x\partial_y\log W)(g_q(y),y)           \tag{12}
```

is uniformly bounded on a fixed disk, and at any $`y=o(1)`$ some derivative through a fixed order J has modulus at least a fixed c. The compactness proof there is uniform here: a failure for arbitrarily large lower cutoffs L would give $`m\to\infty,\ a,b_0\to\theta_*,\ g_q\to0`$ along a convergent subsequence. The limit would force $`\nabla b(Z)\cdot n/(\nabla f(Z)\cdot n)`$ affine in $`b(Z)`$, contradicted at the zero of the denominator as in [M]. We take $`B_0`$ in (3) above the required cutoff.

### 5. Growth needed for a prefix to fail

Fix a prefix and put $`F(x)=u(a+x),\ G(y)=u(b_0+y)`$. Define

```math
\begin{split}
  f_1(t)&=\log\max_{|x|\le e^t}|F(x)|,\qquad
  f_2(t)=\log\max_{|y|\le\beta e^t}|G(y)|,\\
  h_1&=\max(f_1,f_2),\qquad
          f_j^*=\max(f_j,-(1+3\delta)A_*).
 \end{split}                                                        \tag{13}
```

Our goal is $`h_1(-6\lambda R)\le-(1+2\delta)A_*`$. Suppose this fails. On
$`[-5\lambda R,-\lambda R/2]`$ the three convex nondecreasing functions $`h_1,f_1^*,f_2^*`$ have slopes at most $`C A_*/R`$ by the chord to a fixed outer radius. Throughout this interval $`h_1>-(1+2\delta)A_*`$, and the chord of §3 bounds it above by $`-c A_*`$. In particular the slopes are $`O(R^3)`$.

The two-function reduction takes the following form, at the actual $`x=g_q(y),\ y=y_{qp}`$:

```math
\begin{split}
     H_q(y)&=W(g_q(y),y)F(g_q(y))+G(y),\\
     |H_q(y)|&\le e^{-(1+4\delta)A_*}
             +C(|F(x)|^2+|F'(x)|^2+|G(y)|^2+|G'(y)|^2).             \tag{14}
 \end{split}
```

Indeed [M, (13)] uses the tangent lower bound at the old minimizing polygon and evaluation at the new support points at the same normals for the upper bound. The Hessian estimate for the sum of edge values is uniform as a bound by a constant times the **sum** of squared vertex displacements. Other visits use (4) at $`i+1`$; derivatives there cost $`\exp(O(L_{i+1}))`$ by Cauchy. Both this and the factor s are absorbed by $`a_{i+1}E>(1+6\delta)A_*`$; we have $`\delta A_*\ge E^{15/16-o(1)}`$.

Whenever $`e^{-(1+2\delta)A_*-1}\le B\le e^{-c A_*}`$ and the two functions have bounds $`C B`$ on disks about the sample arguments of radii at least $`e^{-C R}`$, the values in (14) are at most $`B e^{-c'\delta A_*}`$. Interpolating at $`P\le p\le 2P`$ costs at most $`\exp(C P^2)`$ in the sum of the absolute Lagrange weights, by (10). This holds in y on bounded disks, and in $`w=y/Y_q-1`$ on bounded disks when used below. Thus for sufficiently small fixed $`\eta`$ in (9) the **interpolant** is at most $`B e^{-c''\delta A_*}`$. The Cauchy remainder is estimated separately: on concentric disks of radii $`r<r_0/2`$, nodes at distance $`o(r)`$ from center, it is at most a constant times the outer bound times $`(3r/r_0)^{P+1}`$, by [T, (13)].

We claim

```math
(h_1)'_+(-5\lambda R/2)\ge c_* P .              \tag{15}
```

This is the three-index argument of [M, Lemma 4]; we detail the estimates to check uniformity. Take $`B=\exp h_1(-5\lambda R/2)`$ and the three reserve q's of (7), with functions $`g_1,g_2,g_3`$. Interpolate as above between y radii $`\beta\mu^{3R},\beta\mu^{7R/2}`$. The bounds at the arguments and on Cauchy disks follow from (10); all nodes are $`o(\beta\mu^{7R/2})`$ from zero. Since $`\delta A_*\gg PR`$, we get

```math
|W(g_j(y),y)F(g_j(y))+G(y)|\le B e^{-c_0 PR}
                          \qquad(|y|\le\beta\mu^{7R/2}).
```

If (15) fails, convexity at $`r=\alpha^2\mu^{4R}`$ gives
$`\exp h_1(\log r)\ge B e^{-c_0 PR/4}`$ for sufficiently small $`c_*`$, since $`m=o(R)`$. If G supplies that maximum, use the last inequality on $`|y|\le\beta r`$, where $`|g_1(y)|<r`$. In either case $`B_F=\max_{|x|\le r}|F(x)|\ge B e^{-c_0 PR/3}`$.

Now $`|F|\le2B_F`$ at radius $`r(1+R^{-5})`$ by the chord slope bound $`O(R^3)`$ from the estimate for $`B_F`$. Let $`x_0`$ maximize on the r circle and solve $`g_1(y_0)=x_0`$ with $`|y_0|\le C r/\alpha`$, by (10) and Rouché. On the disk of radius $`\rho=c r/(\alpha R^5)`$ there, $`|F(g_1(y))|\ge B_F/2`$ by Cauchy with c small. The three $`g_j(y)`$ have diameter $`O(\mu^{KR})`$ and mutual distances at least $`\mu^{(K+3)R}`$: at zero use $`g_j(0)=X_q+O(\alpha^2|X_q|)`$ and the common prefactor in (10); away from zero pair differences change by $`O(|y|\mu^{\min(q,q')})`$, negligible since $`\sigma+s=o(R)`$.

For $`T(x,y)=W(x,y)F(x)`$ take first and second divided differences in x at these three arguments. The common G cancels; Cauchy's derivative bounds on the enlarged x disk give

```math
|T_x(g_1(y),y)|+|T_{xx}(g_1(y),y)|
               \le B_F(e^{-c_0 PR/2}+e^{C R}\mu^{KR}).
```

Indeed dividing errors costs $`O(\mu^{-2(K+3)R})`$, and replacing divided differences by derivatives divided by factorials costs the diameter times a next derivative bound with C independent of K. Differentiate the first expression along $`g_1`$ by Cauchy on the half disk and use $`T_{xx}`$ to isolate $`T_{xy}`$. Since $`T_{xy}-T_x\partial_y\log W=T\partial_x\partial_y\log W`$, (12) there is at most $`e^{-c_0PR/3}+e^{C'R}\mu^{KR}`$ with $`C'`$ independent of K. Yet (12) at $`y_0`$ forces maximum at least $`c\rho^J\ge e^{-C''R}`$. Large K proves (15).

### 6. The annular cost and the separated scales

For the main q's let $`t_q=\log|X_q|`$. By (10), their intervals $`[t_q-3,t_q+3]`$ are disjoint by our fixed spacing, and lie between $`-5\lambda R/2`$ and $`-\lambda R/2`$. Put

```math
J_j=1+(f_j^*)'_+(t_q+3)-(f_j^*)'_-(t_q-3),\qquad
                       \Delta=f_1^*(t_q)-f_2^*(t_q).
```

Dependence on q is implicit. We shall show that at all but $`o(R)`$ indices,

```math
\max(J_1,J_2)\ge c P .                 \tag{16}
```

The total cost is $`O(R+A_*/R)`$, so (16) contradicts (9) upon taking $`K_1`$ large. All constants in (16) are independent of $`K_1,K_2`$ and of the stage.

Use the amplitudes and normalized functions

```math
\begin{array}{ll}
 B_1=\max_{|z|\le1}|F(X_qz)|,& \varphi_1(z)=F(X_qz)/B_1,\\
 B_2=\max_{|z|\le1}|G(Y_qz)|,& \varphi_2(z)=G(Y_qz)/B_2,\qquad
 B=\max(B_1,B_2).
 \end{array}
```

The log ratio of $`|Y_q|`$ to $`\beta |X_q|`$ is exponentially small in R and costs $`o(1)`$ for the floored functions. Thus B satisfies the hypotheses after (14). The larger component has its floor inactive across the interval of width six. So does the smaller if $`|\Delta|\le P(m+\log E)`$: the floor margin $`\delta A_*`$ dominates this quantity and $`A_*/R`$. For each component with inactive floor choose $`D_j`$ a nearest integer to the right slope at $`t_q`$. Then

```math
|\varphi_j(z)|\le e^{J_j+1}|z|^{D_j}
                                   \quad(e^{-1}\le |z|\le e).       \tag{17}
```

Indeed the excess over the supporting line is bounded by the change of slope times distance; the shift for $`Y_q`$ costs $`o(1)`$ with or without a corner. Rounding is harmless. We need two consequences of [M, §6]:

* If $`\psi_j(z)=z^{-D_j}\varphi_j(z)`$ is at most $`e^{-c P V}`$ in modulus on $`|z-1|\le e^{-C V}`$ for some $`V\ge1`$, then $`J_j\ge c'P-O(1)`$. Three circles out to a fixed disk at 1 and then a bounded chain of disks in the annulus give the initial small bound weight at least $`c''/V`$ on the unit circle, where $`\psi_j`$ has maximum one.
* The same holds if instead this small bound holds for

```math
z^{l-D_j}\varphi_j^{(l)}(z)/(D_j)_l,\qquad
             1\le l\le D_j/10,\quad (D)_l=D(D-1)\cdots(D-l+1),
```

provided $`l\asymp P`$. Indeed, writing $`D=D_j`$, we can assume $`J_j+1\le D/20`$; (17) bounds the kth coefficient by $`e^{J_j+1-|k-D|}`$. The multiplier $`(k)_l/(D)_l`$ is at most $`\exp(2l(k-D)_+/D)`$ and on $`|k-D|\le2(J_j+1)+5`$ is at least $`e^{-C(J_j+1)}`$. The coefficients outside this range sum in modulus to less than half. Thus the displayed function is bounded by $`e^{J_j+O(1)}`$ on the half annulus and reaches $`e^{-C(J_j+1)}`$ somewhere on the circle, giving the same conclusion. We apply these estimates **after** normalization; we do not assume $`m\gg\log E`$.

Write $`w=y/Y_q-1`$, and set

```math
X(w)=g_q(Y_q(1+w))/X_q,\qquad
   W_q(w)=W(X_q X(w),Y_q(1+w)),\qquad
   \mathcal H(w)= B_1 W_q(w)\varphi_1(X(w))+B_2\varphi_2(1+w).
```

Then $`X(0)=1,\ |X'(0)|\asymp\alpha^2,\ |X(w)-1|\le C\alpha^2|w|`$ on $`|w|\le\alpha^{-1}`$. On any sufficiently small centered disk of radius r, the image contains the disk of radius $`c\alpha^2 r`$ at 1 by the derivative bound and Cauchy, or Rouché. The sample w's are within $`\exp(-\lambda P+O(R))`$ of zero. On $`|w|\le E^{-8}`$ the two terms are bounded by $`C B`$, by (13) and the slope bounds. The same holds on Cauchy disks at their own arguments of radii $`|X_q| E^{-8}/4,\ |Y_q| E^{-8}/4`$, respectively.

If $`|\Delta|\ge P(m+\log E)`$, interpolation from that outer disk to radius $`\alpha^2 E^{-12}`$ bounds $`\mathcal H`$ by $`B e^{-cP(m+\log E)}`$ there, by (14) and $`P(m+\log E)=o(\delta A_*)`$. The smaller component has the same bound by the floored slopes. For the larger, divide by its monomial, at cost $`e^{o(1)}`$; $`W_q`$ is a bounded unit. The image estimate for X and the first consequence of (17) with $`V=m+\log E`$ give (16).

For all remaining q both components are active above the floor. By (15) at least one of their right slopes is $`\ge c_*P`$. Except for $`O((m+\log E)\log E)=o(R)`$ indices, these two slopes are within a factor two of one another. Indeed group the larger one in geometric bins of ratio $`5/4`$, fixing also which is larger. Between any two indices in the same bin with the other slope less than half the larger at both ends, monotonicity bounds the difference of slopes below in absolute value by a fixed multiple of P, with fixed sign. The endpoint values of $`\Delta`$ then bound the distance between the indices in log radius by $`C(m+\log E)`$. There are $`O(\log E)`$ bins. For the rest write

```math
D=D_2\ge c_*P/3,\qquad 1/3\le D_1/D\le3 .               \tag{18}
```

Suppose $`J_1,J_2\le\varepsilon P`$ with $`\varepsilon`$ a sufficiently small fixed constant.

First take $`D/P\le\alpha^{-1/8}`$. On $`|w|\le\alpha^{1/4}`$, (17) bounds both terms by $`C B\exp(\varepsilon P+C P\alpha^{1/8})`$. Interpolating to $`|w|\le\alpha^{1/2}`$ gives

```math
|\mathcal H(w)|\le B e^{-\lambda mP/6},
       \qquad
       |W_q(w)\varphi_1(X(w))|\le C e^{\varepsilon P+C P\alpha^{7/8}}
                               \quad (|w|\le\alpha^{-1})              \tag{19}
```

with the first estimate only on the inner disk. For the first, use (14) for the interpolant, and the ratio $`\alpha^{1/4}`$ for the remainder; for the second use the displacement bound for X. All constants are uniform once the lower cutoff for m is sufficiently large.

Choose $`l=\lfloor\gamma P\rfloor`$, with fixed $`0<\gamma<\min(c_*/100,1/100)`$. If $`|\log(B_1/B_2)|\ge\lambda m l/10`$, the smaller term on the inner disk is bounded by $`B e^{-c m l}`$ by (17), since $`D\alpha^{1/2}\le P\alpha^{3/8}`$. Subtraction in (19), division by the larger monomial and propagation with $`V=m`$ prove (16). Otherwise Taylor truncate $`W_q\varphi_1(X)`$ below degree l. Its tail on the inner disk is at most $`C e^{\varepsilon P+C P\alpha^{7/8}}\alpha^{3l/2}`$. Hence $`\varphi_2(1+w)`$ is within $`e^{-\lambda ml}`$ of a polynomial of degree below l there. On the concentric half disk its normalized derivative in the second consequence of (17) is at most

```math
e^{-\lambda ml+C D\alpha^{1/2}}
                   \frac{l!}{(D)_l}(2\alpha^{-1/2})^l
                              \le e^{-\lambda ml/3}.
```

This gives (16), including when m is a large constant independent of E.

### 7. The two rapidly growing terms

It remains to prove (16) when $`D/P>\alpha^{-1/8}`$. Now

```math
V=\log(D/P)>\lambda m/8,\qquad V=O(\log E).
```

The previous argument need not work: neither monomial has to be nearly constant on a disk of radius $`\alpha^{1/2}`$. We use the Taylor coefficients themselves.

Interpolate on the outer w disk of radius $`E^{-8}`$ down to radius $`e^{-\lambda P/2}`$, using the estimates before (18). The remainder there is at most $`B\exp(-\lambda P^2/2+O(P\log E))`$, and the interpolant is at most $`B e^{-c\delta A_*}`$, with $`c\delta A_*\ge\lambda P^2`$ by reducing $`\eta`$. Thus

```math
|[w^j]\mathcal H|\le B e^{-c'P^2}
                               \qquad(0\le j\le P/4).               \tag{20}
```

Make the analytic change

```math
z=\log(1+w)-(D_1/D)\log X(w)
```

and divide by $`X(w)^{D_1}`$. By (18) and $`X'(0)=O(\alpha^2)`$ the inverse is defined with uniform bounds on a fixed disk. On a smaller such disk put

```math
f(z)=W_q(w)\psi_1(X(w)),\qquad g(z)=\psi_2(1+w).
```

Both are bounded by $`C e^{\varepsilon P}`$. By (20),

```math
\left|[z^j]\left(B_1 f(z)+B_2 e^{Dz} g(z)\right)\right|
                     \le B e^{-c''P^2}\qquad(0\le j\le P/4).        \tag{21}
```

Indeed only the jets in (20) enter; on a z disk of radius $`E^{-10}`$ the inverse has size $`O(E^{-10})`$ and the dividing monomial costs at most two. Coefficient extraction costs $`\exp(O(P\log E))`$.

If $`\log(B_1/B_2)\ge PV/1000`$, take $`0\le j\le P/5000`$. The coefficients of $`e^{Dz}g`$ there are bounded by $`\exp(jV+C P)`$, using $`D^j/j!`$ times the geometric coefficient bound for g. Hence by (21) those of f are at most $`e^{-cPV}`$, taking the lower cutoff on V large. On the disk $`|z|\le e^{-V}`$ the remaining Taylor tail is at most $`e^{-c'PV}`$ as well. Dividing by W gives that bound for $`\psi_1`$ on a disk of radius $`c\alpha^2 e^{-V}\ge e^{-C V}`$ about 1. By (17) this costs $`J_1\ge c''P-O(1)`$.

Otherwise write $`g_k=[z^k]g`$, $`r=\lfloor P/32\rfloor`$, and use the polynomial

```math
Q(j)=\sum_{0\le k<r}(j)_k D^{-k}g_k.
```

For integers $`P/8\le j\le P/4`$, multiplying the jth equation in (21) by $`j!/(B_2 D^j)`$ gives

```math
|Q(j)|\le e^{-PV/50}.                    \tag{22}
```

In fact the terms $`r\le k\le j`$ are bounded in sum by $`\exp(-rV+C P)`$, the term from f by $`\exp(PV/1000-jV+C P)`$, and the error in (21) is still exponentially small in $`P^2`$ since $`V=O(\log E)`$. This proves (22) for a sufficiently large fixed lower cutoff on V. Interpolate Q through r consecutive integers there to $`0,\ldots,r-1`$. This costs $`\exp(O(P))`$: numerators in the Lagrange products are bounded by $`P^{r-1}`$, denominators are the products $`i!(r-1-i)!`$. Taking kth forward differences at zero now gives

```math
|g_k|\le \frac{2^k D^k}{k!}\exp(-PV/50+C P)
                    \le e^{-cPV}\qquad (0\le k\le P/200).
```

The last step uses $`D^k/k!\le e^{kV+O(P)}`$. The remaining Taylor tail is again $`e^{-c'PV}`$ or smaller on $`|z|\le e^{-V}`$. It follows that $`\psi_2`$ has that bound on a disk of radius $`e^{-C V}`$ about 1. Thus this case costs $`J_2\ge c''P-O(1)`$.

Taking $`\varepsilon`$ small proves (16). Summing as indicated there, and choosing $`K_1`$ large in (9), proves the intermediate target:

```math
|u(a+\zeta)|\le e^{-(1+2\delta)A_*}
                         \qquad(|\zeta|\le\mu^{6R})                 \tag{23}
```

for every prefix in (8).

### 8. One interpolation over the whole tree

We merge (23) without spending a fixed fraction of the exponent at each of the $`s-i`$ levels. About every center a take n equally spaced real nodes in its disk of (23), with

```math
n=\left\lceil\frac{K_3 A_*}{U L}\right\rceil,\qquad
                  D_*=n U\asymp K_3 A_*/L .
```

Here $`K_3`$ is a large fixed number; the quantity rounded is large by (8)–(9). These are interpolation nodes for u, not additional measurements. All lie in a fixed disk in the strip about $`\theta_*`$. Interpolate u from them to $`|\theta-\theta_*|\le\mu^{4L}`$ using that fixed disk. Since every node is within $`C\mu^L`$ of $`\theta_*`$, the remainder is at most $`C\exp(-c L D_*)`$, hence below $`e^{-2A_*}`$ for large $`K_3`$.

For any fixed node we bound the positive logarithms of the Lagrange factors

```math
\left|\frac{\theta-\xi'}{\xi-\xi'}\right|
```

as $`\xi'`$ ranges over the other nodes. For different m they cost $`O(1)`$ apiece. Indeed the numerator is at most $`C\mu^{m'}`$ and separation is at least $`c\mu^{\min(m,m')}`$, by the expansion of $`\theta_m`$, the spacing and the smaller later movements. For a first different gap $`k_j`$, $`j>i`$, the cost is $`O(L_j)`$, by (11) and the geometric growth of lengths: the common preceding factor in (11) gives separation of the first two shifts at fixed spacing, and subsequent movements cannot cancel half of that distance. In detail, the next length exceeds six times the present length in the k ranges and the logarithms of the prefactors are $`O(j-i+1)`$; the tail of upper bounds is a small fraction of the first shift. The comparison at the first differing length uses its **shorter** value. The radii $`\mu^{6R}`$ are smaller still. Finally other nodes on the same leaf cost $`O(R+\log n)=O(R)`$ apiece.

Let $`U_j`$ be the prefix count through index j, using m at index i, so $`U_{s-2}=U`$. The total at a node is at most

```math
C D_*\left(1+\sum_{j=i+1}^{s-2}\frac{L_j}{U_{j-1}}+\frac{R}{U}\right)
                         \le \delta A_*/2 .                          \tag{24}
```

To see the last inequality, after division by L the first term is $`1/L`$, and the last at most $`\delta/K_2`$. The first term of the divided sum is at most $`C L_{i+1}/L_i^2`$. Consecutive terms have ratio at most $`C L_{j+1}/L_j^2`$, since no truncated cardinality occurs in their denominators. By (3)

```math
L_{j+1}/L_j^2\le C/(B_0(j+1)^{12}).
```

Thus the middle cost after division by L is at most $`C/(B_0(i+1)^{12})`$. Choose $`K_2`$ and $`B_0`$ sufficiently large. Together with (23), (24) and $`\log D_*=o(\delta A_*)`$, interpolation now gives a strict bound below $`e^{-A_*}`$ on the very disk defining $`A_*`$. This is the desired contradiction, proving (4).

For the order of constants, the geometric estimates, the reserve index K and the spacings require only fixed lower cutoffs. First fix $`\eta`$ small for interpolation, then $`K_1`$ large for (16) and (9), then $`K_3`$ for the remainder and $`K_2`$ for (24). The scale factor $`B_0`$ can be taken large last, including for (8), (19), (22) and (24). All estimates involving $`o(1)`$ in E then hold uniformly in the indicated range of s. The comparison constants in $`A_*\ge c E L/L_{i+1}`$ and in the upper bound on the disk of radius $`\mu^{L/2}`$ use ratios of logarithmic radii, not a factor depending on $`B_0`$.

### 9. Returning to the two budgets

From (4) at the first stage, three circles to a fixed disk about $`\theta_*`$ and a bounded chain of fixed disks around the real circle give

```math
\|u\|_\infty\le \exp(-c E/L_1)
                           \le \exp(-c' E^{1-2^{-s}}).
```

The real sup norm equals Hausdorff distance. The upper construction with parameter E thus holds with absolute comparison constants in s. It holds also for $`s=1,2,3`$ by [V, T] and the three-visit start of §3, with the same word length bound after adjusting constants.

First suppose repetitions for noise amplification are not needed, and put $`a_s=1-2^{-s}`$, $`T'=\min(N,H^{a_s})`$. Take $`E=(\epsilon T')^{1/a_s}`$ for small fixed $`\epsilon>0`$. If necessary replace s in the **construction** by

```math
s'=\min(s,\lfloor\log_2\log E\rfloor).
```

Then $`E^{a_{s'}}\le E^{a_s}`$, and it is at least $`e^{-2} E^{a_s}`$ since, when truncated, $`2^{-s'}\log E\le2`$. We have the required budgets and error $`e^{-cT'}`$, with word length $`O(\sqrt E)`$. This gives (1) when $`\log s\le H`$, including $`H=\infty`$ with N finite.

Finally if $`\log s>H`$, take $`E=\epsilon T_*`$ and $`s'=\lfloor\log_2\log E\rfloor`$. We have $`T_*\le 2\log s`$, so $`s'\le s`$ for large $`T_*`$. Repeat every chosen word $`\lfloor s/s'\rfloor`$ times in the same reading. Dividing the perimeter difference by that factor gives effective precision exponent at least $`H+\log s-\log(2s')\ge C E`$ for sufficiently small $`\epsilon`$. Again $`E^{a_{s'}}\asymp E`$, giving (1) with at most N readings. This completes the proof. $`\square`$

The double-logarithmic transition concerns visits **per word**; the proof makes no claim that the total number of collisions in all words is optimal.
