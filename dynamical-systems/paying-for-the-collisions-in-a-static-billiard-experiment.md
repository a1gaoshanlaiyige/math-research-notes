# Paying for the collisions in a static billiard experiment
## Four budgets and a piecewise power law

*Research draft. Proposed proof, not externally reviewed or formalized.*

> **导读**　平面上三座解析凸障碍，两座已知。用若干条周期轨道的周长恢复第三座，若每条最多碰这座障碍 s 次，周长精度是唯一限制时有一个已知的幂次。可是读一条一万次碰撞的轨道和读一条十次碰撞的轨道，真的应该算同样的成本吗？
>
> 这里给出每条轨道及整张清单的碰撞预算，连同读数个数和绝对误差，一共四种限制。固定 s 时，答案是有限个单项式的最小值。上界清单预先写好；即使允许根据此前读数挑下一条，量级也不能改善。证明的关键是按相对精度递归，再把解析函数的零点分配给不同的轨道前缀。用绝对精度递归，恰好会在多个间隔都碰到预算上限时失效。

### 1. Statement

The first two obstacles are fixed disjoint compact convex bodies in the plane, with analytic boundaries of positive curvature. The unknown third body D has the same regularity. It lies in a fixed compact subset of the open region on no line meeting both known bodies, on a specified side of their line of closest points. Its support function h is holomorphic and bounded by a fixed constant in a fixed strip about the real axis; on the real circle $`h+h''`$ has a fixed positive lower bound. For lower bounds assume one admissible member with strict margins, including in placement.

We use the following notes:
- [V, One visit or two: the precision of a static billiard measurement](one-visit-or-two-the-precision-of-a-static-billiard-measurement.md);
- [T, Three visits to an unknown analytic scatterer](three-visits-to-an-unknown-analytic-scatterer.md);
- [M, The precision of finitely many visits to an analytic scatterer](the-precision-of-finitely-many-visits-to-an-analytic-scatterer.md).

Consider cyclic words on the obstacle labels, successive letters distinct including the join, with at most s visits to 3. Read the perimeter of the corresponding periodic trajectory. Charge the number of **all** letters, including repeats, as the number of collisions. A list has:
- at most N words;
- absolute error at most $`e^{-H}`$ per reading;
- at most B letters in each word;
- at most T letters in total.

Budgets are at least one and may be infinite. Use deterministic procedures. For a transcript, take the Hausdorff diameter of the set of bodies compatible with all readings to the indicated accuracy. Let $`\mathcal E`$ be the infimum over procedures of the worst such diameter, ignoring incompatible transcripts. Thus constants of two in error radii are immaterial. Either require a fixed list or allow adaptive selection with all budgets imposed on every run. Infinite lists, if used, are understood as sequences. For the fixed-list upper bound we even restrict to concatenations of blocks $`w_j=3(12)^{j-1}1`$.

**Theorem 1.** Fix a positive integer s. Write $`q_j=2^{s-j}`$ and

```math
\begin{split}
        X&=\min\left\{N,\ \min_{0\le j\le s}
          \left(H^{1-1/q_j} B^{j/q_j},\
                 H^{(q_j-1)/(q_j+j)} T^{j/(q_j+j)}\right)\right\}.
 \end{split}                                                        \tag{1}
```

A zero power is one, even at infinity. For X finite and sufficiently large, in each formulation,

```math
e^{-C X}\le \mathcal E\le e^{-c X}.          \tag{2}
```

Constants may depend on s and the fixed data. The same comparison holds on replacing collision counts by perimeters, up to fixed factors in budgets: every flight length has uniform positive lower and finite upper bounds.

For example, for two visits the negative log precision is comparable to

```math
\min(N,H^{3/4},\sqrt{HB},B^2,(HT)^{1/3},T^{2/3}).
```

For exact readings it is comparable to $`\min(N,B^s,T^{s/(s+1)})`$. To obtain the unrestricted noise order $`H^{1-2^{-s}}`$, the necessary orders $`N\gtrsim H^{1-2^{-s}},\ B\gtrsim\sqrt H,\ T\gtrsim H^{3/2-2^{-s}}`$ are jointly sufficient. The constants in this paper are not asserted uniform in s.

### 2. Lower bounds with a variable cost

Run the procedure with exact responses at a strict member. At its visit angles we will make a nonnegative perturbation v of the support. By [V, §6] a product of n factors

```math
v(\theta)=\epsilon_0\prod_{i=1}^n
                 \frac{1-\cos(\theta-\theta_i)}{D_0}
```

(where each factor is divided by $`D_0`$) is admissible as an increment for a sufficiently large fixed denominator and small fixed $`\epsilon_0>0`$; each normalized factor is at most one on the circle. Its maximum is at least $`\epsilon_0 e^{-Cn}`$ by averaging the log. Each perimeter decreases by no more than twice the sum of the increments at its old visits, by inclusion and the supporting linear form of the old minimizing polygon. A factor per old visit therefore gives the N bound, with at most $`sN`$ factors. These constructions keep the very same transcript.

For a per-word cutoff b we claim that all words of length at most b can be handled simultaneously, to tolerance $`e^{-H}`$, with

```math
O_s(H^{1-1/q_j} b^{j/q_j})                 \tag{3}
```

factors for any j. The $`j=s`$ bound, including $`H=\infty`$, follows by including all angles, since there are $`O_s(b^s)`$ itineraries marked at label 3: each gap has a length and a starting letter, and alternates. When b is infinite use (3) only at $`j=0`$ with finite H. We can take $`b\ge1`$.

For finite H let $`h=\lceil H+\log(2s)\rceil`$. On the two-sided periodic marked itineraries let d be the common radius of agreement about the mark, and use $`K=\min(h,1+d)`$. Identical itineraries have kernel h. At every finitely supported probability the average kernel between independent samples is at least

```math
c_s(h/b^j)^{1/q_j}.                     \tag{4}
```

In fact expose the two outward first letters and keep them known at each end of the connected segment already exposed. Reveal the shorter of the two next gaps in alternating letters, breaking ties to the left, specifying its length l, the side, whether it closes the cycle and, if not, the new first letter. There are at most a fixed number of children per l, including when the two outward gaps are the same cyclic gap. A closed node fixes the itinerary; there are at most s steps. If the energy for each child is at least A, the current energy is at least $`A/(Cb)`$ by conditioning on equal children. It is also at least $`c\sqrt A`$. Indeed a median r of $`\min(l,h)`$ gives energy at least $`r/4`$ by common alternation, and if $`r<h`$, at least $`A/(Cr)`$ by the mass on $`O(r)`$ children of lengths at most r. Both rules hold also as lower estimates at an already closed node, for $`A\le h`$. Starting at h, use the first rule j times and the second $`s-j`$ times; the initial split costs at most four. This proves (4).

Greedily add marks whose sum of kernels with all earlier choices is less than $`C_1 h`$, until no such mark exists. The ordered sum after n additions is at most $`(2C_1+1)nh`$, including the diagonal, so (4) bounds n as in (3). At these selected angles put the factors above. The coding estimate of [V, §6] bounds angular distance by $`C e^{-c d}`$, so each corresponding factor at any other marked angle is at most $`e^{-c'K}`$, increasing the denominator if necessary. Large $`C_1`$ suffices. This proves (3).

Use (3) first with $`b=B`$. For $`j>0`$ and finite T, let $`X_j`$ be the T monomial of (1) and take $`b=T/X_j`$. The words longer than b in the transcript number at most $`X_j`$; put an extra factor at each of their old visit angles. The shorter ones cost $`O_s(X_j)`$ factors by (3), or none if $`b<1`$. At $`j=s`$ use exact vanishing even with infinite H. This proves all lower bounds.

### 3. A relative estimate

Let $`\mu=e^{-\lambda}\in(0,1)`$ be the stable multiplier of the closest two-cycle per two collisions. For compared bodies write $`u=\widetilde h-h`$ and center at the minimizing normal angle $`\theta_*`$ of the free arm f for the first table, as in [T, §3]. For t large write

```math
D(t)=-\log\max_{|z|\le\mu^t}|u(\theta_*+z)|.
```

We exclude $`u\equiv0`$. Thus D is nondecreasing and concave by three circles, with a uniform lower bound at a fixed starting t.

Use real parameters $`1\ll L\le b`$, with L tending to infinity, and let

```math
L_1=L,\qquad L_{i+1}=\min(b,L_i^2),\quad
    Z=\prod_{i=1}^s L_i,\quad E=L Z,\quad P=L_s.                      \tag{5}
```

The following is the main assertion.

**Lemma 2.** A fixed list of at most $`C_s Z`$ words of at most s blocks per word and at most $`C_s P`$ letters each has the property that if all perimeter discrepancies are $`\le e^{-H_0}`$, $`H_0\ge C_s E`$, then

```math
D(3L)\ge \min\{2^{-s}H_0,\ D(L/2)+c_s E\}.              \tag{6}
```

For $`s=1,2`$ use [V, §§4–5]. Here are the scale details. For $`s=1`$ take indices in $`[L,2L]`$ at fixed large spacing and the two additional indices near $`3L`$ of [V, (16)]. The intermediate nodes of [V, (15)] have $`|\theta-\theta_*|\le C\mu^L`$ with mutual separation at least $`e^{-CL}`$. For $`s=2`$ take row indices in that same range, and in each row column indices in $`[K P,2K P]`$ at fixed large spacing with the two additional consecutive indices near $`3K P`$, K a large fixed constant. By [V, (13),(16),(18)] both table angles in a row are within $`C\mu^{KP}`$ of the first table's row center $`\theta_m=\theta_*+c_D\mu^m+O(m\mu^{2m})`$, $`c\le|c_D|\le C`$. The intermediate nodes can be taken separated by $`e^{-CP}`$ in the row and by $`e^{-CL}`$ across rows. Alignment errors are negligible since $`H_0/P\to\infty`$. At all these nodes $`|u|\le C e^{-H_0}`$.

Interpolate to the $`3L`$ disk from the indicated $`\asymp Z`$ nodes using the $`L/2`$ circle. At each node the sum of positive inverse log distances is $`O(L^2)`$ for one visit; for two it is $`O(P^2+L^2P)=O(E)`$, since $`P\le L^2`$. Thus the interpolant is at most $`e^{-3H_0/4}`$ with the prescribed large constant. The Cauchy remainder is at most $`e^{-D(L/2)-cE}`$, by the factor $`O(\mu^{L/2})`$ per node and [T, (13)]. This proves (6) with room to decrease c.

For the step $`s\ge3`$ put

```math
R=L_{s-1},\qquad E'=L_2^2\prod_{j=3}^s L_j=E L_2/L^2.
```

Use the list for $`s-1`$ with first scale $`10L_2`$ and cutoff $`10b`$. Each new scale is comparable to the corresponding old $`L_j,\ j\ge2`$, with factors depending only on s, by (5). This costs $`O_s(Z/L)`$ words and $`O_s(P)`$ letters per word. Suppose, towards a contradiction, that

```math
D(3L)<2^{-s}H_0,\qquad
      A=D(3L)-D(L/2)<\varepsilon E,                                 \tag{7}
```

where $`\varepsilon`$ is sufficiently small, to be fixed last. Since $`5L_2>3L`$, induction gives

```math
D(30L_2)\ge D(3L)+c_0 E',\qquad
       A\ge c E' L/L_2,\qquad \min(A,E')/R^2\longrightarrow\infty.    \tag{8}
```

The second bound follows by concavity; for the third use $`E'\ge R^2P`$ and $`P\ge L_2`$. Also $`E'\ge P^2`$. The chord to a fixed outer disk gives $`D(L/2)\ge c A-O(1)`$. The possibly much smaller **increment** $`E'`$, not E, is the available suppression of deeper contacts.

### 4. The remaining list and its geometry

Use cyclic gaps in the order

```math
B_1\xrightarrow{m} A_1\xrightarrow{k_2} C_2\longrightarrow\cdots
  \xrightarrow{k_{s-2}} C_{s-2}\xrightarrow{q} C_{s-1}
                      \xrightarrow{p} B_1 .
```

An arrow j indicates the alternating string of $`w_j`$. When $`s=3`$ there are no k's and q starts at $`A_1`$. A prefix consists of m and all k's. Take fixed large spacing for each prefix index in the intervals

```math
m\in[L,2L],\qquad k_j\in[D_j L_j,2D_j L_j].
```

Choose $`D_2\ge100`$, successive $`D_j`$'s larger by a factor at least 20. Put $`\sigma=\sum k_j`$. Use

```math
\begin{split}
     Q&=\lceil D_* R\rceil,\qquad q\in[Q,2Q]
                           \cup\{KQ,(K+1)Q,(K+2)Q\},\\
     &\hspace{35mm} p\in[1,2D_{**}P].                              \tag{9}
 \end{split}
```

Use fixed large spacing in the main q interval. Here $`D_*`$ is sufficiently large, including $`m+\sigma\le Q/100`$, and $`K,D_{**}`$ large as specified below. All indices are integers. This takes $`O_s(Z)`$ words of $`O_s(P)`$ letters. In the proof use only

```math
n\le p\le2n,\qquad
       n=\lfloor\min(D_{**}P,\ \eta\sqrt{\min(A,E')})\rfloor,         \tag{10}
```

where $`\eta>0`$ is small fixed. For any required fixed $`\Lambda`$, by (8) and the choice of $`D_{**}`$ we have $`n\ge\Lambda Q`$ for large L; also $`n=O_s(Q^2)`$. Choosing a sublist in the proof does not affect the measurement plan. Here and below all constants in this step are independent of $`\varepsilon`$.

At an infinite gap use the two decoupled free arms. At $`q=p=\infty`$ write a and b' for the two angles at $`A_1,B_1`$, respectively, **relative to** $`\theta_*`$. They are both within $`C\mu^{100 L_2}`$ of $`\theta_m-\theta_*`$ (when $`s=3`$, both equal it). At fixed q and $`p=\infty`$ let $`X_q,Y_q`$ be the additional displacements from these centers. With $`\alpha=\mu^m,\ \beta\asymp\alpha,\ \beta>0`$ independent of q, the estimates needed are

```math
\begin{split}
        &|X_q|\asymp\mu^{q+\sigma},\qquad
               |Y_q|=\beta |X_q|(1+O(|X_q|/\alpha)),\\
        &x=g_q(y),\quad g_q(Y_q)=X_q,\quad
          c\alpha\le|g'_q|\le C\alpha,\quad
                             \|g_q-g_\infty\|\le C\mu^q,\\
        &y_{qp}=Y_q+d_q\mu^p+O(p\mu^{2p}),\qquad c\le |d_q|\le C ,
 \end{split}                                                        \tag{11}
```

where x,y are the two additional displacements on the actual words, $`y=y_{qp}`$, and the analytic graphs use a uniform disk. All C angles are within $`C\mu^{100L_2}`$ of $`\theta_*`$. In the case $`s=3`$ take $`D_*\ge100`$.

These are [M, Lemma 2], whose proof applies also with the present fixed large scale ratios. In detail, for an edge j use the cost, up to a constant, $`f(z)+f(z')-\mu^j b_1(z)b_1(z')+O(j\mu^{2j})`$ and for p the common free gradient parameter of [T, (2)–(5)]. The term $`b_1`$ and its derivative along the boundary at $`\theta_*`$ are nonzero. The implicit equations at the normal angles have uniformly positive uncoupled diagonal. Adding the next edge j to the open path moves the $`A_1`$ angle by

```math
d\,\mu^{j+\sigma'}+O(j\mu^{2j}),\quad c\le|d|\le C,
```

where $`\sigma'`$ sums preceding k's and d is independent of j. Indeed the inverse endpoint entry has the product of the mixed derivatives along the path, by the tridiagonal cofactor. The error is negligible since $`j>2\sigma'`$. For $`p=\infty`$ the $`B_1`$ equation gives y as a function of x, independent of q, with derivative of modulus $`\asymp\alpha`$ at zero. The p parameter has uniformly nonzero effect at $`B_1`$; invert there to get (11), using the same mixed derivative on the m edge for $`g_\infty'`$. These arguments use only estimates on fixed smaller disks.

For prefixes first differing at j, counting m as the first index, the a centers are separated by at least $`e^{-C L_j}`$; for distinct m use at least $`c\mu^{\min(m,m')}`$. Indeed the first differing shifts have a common preceding factor and the later shifts are negligible. For equal m the b' separations are at least $`c\alpha`$ times the corresponding a separations, by the $`B_1`$ equation (real derivative of fixed sign and modulus comparable to $`\alpha`$ throughout the short interval). Thus the disks of radius $`\mu^{Q/4}`$ about the a centers are disjoint, and likewise separately for b', by taking $`D_*`$ large. These two families need not be disjoint from one another.

Use the analytic weight W of [M, Lemma 3], the ratio of the length-gradient magnitudes at $`A_1,B_1`$, evaluated at the two arguments $`a+x,b'+y`$ relative to $`\theta_*`$. It depends only on these two angles and the m edge by the reflection law. Write it as $`W(x,y)`$. Both W and its reciprocal are uniformly bounded. For

```math
\alpha^{-1}(\partial_x\partial_y\log W)(g_q(y),y)        \tag{12}
```

some derivative through a fixed order J has modulus at least a fixed c at any $`y=o(1)`$. Indeed the compactness proof in [M] requires only $`m\to\infty,\ a,b'\to0,\ g_q\to0`$. This is the nonseparability used below.

### 5. Charging zeros to prefixes

We need a prefix where variations are controlled even **relative** to the central value in (7). All roots here are counted with multiplicities, in coordinates relative to $`\theta_*`$. On the disk of radius $`\mu^{L/2}`$ divide u by Blaschke factors for its roots in $`|z|\le\mu^{3L/4}`$. Let r be their number. At a maximizing point $`z_*`$ of the $`3L`$ disk each factor has modulus $`\le C\mu^{L/4}`$; the quotient v is bounded above in modulus by $`e^{-D(L/2)}`$. Hence

```math
r\le C A/L .
```

On the smaller root disk $`\log(e^{-D(L/2)}/|v|)`$ is nonnegative harmonic, with value at $`z_*`$ at most A. Thus on $`|z|\le C\mu^L`$ the variation of $`\log|v|`$ is $`O(A\mu^{L/4})=o(1)`$ by Harnack. The variation from all Blaschke denominators is likewise $`o(1)`$. Here and below E is at most a fixed power of L.

Choose a prefix uniformly, among

```math
U\asymp_s\prod_{j\le s-2} L_j
```

choices. For any one root z, writing $`\rho=\mu^{6Q}`$, we have

```math
\mathbb E\log^+\frac{|z-z_*|}{\max(\rho,|z-a|)}
   \ \le\ C\left(1+\sum_{j=2}^{s-2}\frac{L_j}{\prod_{i<j}L_i}
                           +\frac{Q}{U}\right)
   \ \le\ C' L_2/L.                                                 \tag{13}
```

To see this, take a nearest a center to z. At any other center the denominator is at least half its separation from the nearest. If m already differs, the ratio is bounded: $`|z-z_*|\le |z-a|+C\mu^m`$ and use the m separation. If the first difference occurs at j, the cost is $`O(L_j)`$ on a set of probability $`O_s(1/\prod_{i<j}L_i)`$. At the chosen center the cost is $`O(Q)`$. For the last estimate in (13) use $`L_{j+1}\le L_j^2`$, including the last term for $`j=s-1`$.

The circle mean of $`\log|a+\rho e^{it}-z|`$ is $`\log\max(\rho,|z-a|)`$. It follows from (13) that the expected positive deficit of the log maximum about a at radius $`\rho`$, compared to $`-D(3L)`$, is at most

```math
C A L_2/L^2+o(1)\le C\varepsilon E'+o(1).
```

Thus for at least half of all prefixes,

```math
\max_{|\xi|\le\rho}|u(\theta_*+a+\xi)|
                               \ge e^{-D(3L)-c_0E'/4}.             \tag{14}
```

This is why the relative version of induction permits an arbitrary number of saturated scales.

Let $`r_a,r_{b'}`$ be the counts in the two disks of radius $`\mu^{Q/4}`$ about a and b'. We claim that for every prefix satisfying (14),

```math
r_a+r_{b'}\ge c Q n .                    \tag{15}
```

Before proving this, it gives the contradiction: the separate disjointness implies

```math
C A/L\ge r\ge c UQn
           \ge c' (E/L)\min(1,\sqrt A/P)
           \ge c' \sqrt{E A}/L ,
```

using (10), $`E\ge E'\ge P^2`$, and $`A<E`$. This contradicts (7) for $`\varepsilon`$ small. It remains to justify the local charge.

### 6. A local charge even when the last two ranges are comparable

Fix such a prefix. Use

```math
\begin{split}
 F(x)&=u(\theta_*+a+x),\qquad G(y)=u(\theta_*+b'+y),\\
 f_1(t)&=\log\max_{|x|\le e^t}|F(x)|,\qquad
 f_2(t)=\log\max_{|y|\le\beta e^t}|G(y)|,\qquad h_0=\max(f_1,f_2).
 \end{split}
```

The functions of t are convex and nondecreasing. Throughout

```math
-5\lambda Q\le t\le-\lambda Q/2
```

their slopes are at most $`C(1+r_a+r_{b'})`$. Indeed in passing from t to $`t+1`$ the logarithms of all factors except the nearby root factors vary by $`o(1)`$, by §5 and the bound $`C r\mu^{Q/4}`$ for the more distant roots. A polynomial of degree l has log maximum increasing by at most l under this dilation, by reversing the polynomial. Apply this to the nearby factors and use convexity. We may assume $`r_a+r_{b'}\le Q n`$, so all slopes are $`O_s(Q^3)`$. We have

```math
-D(3L)-c_0E'/4\le h_0(t)\le -c A                            \tag{16}
```

by (8),(14).

At the measured y values put

```math
H_q(y)=W(g_q(y),y)F(g_q(y))+G(y).
```

Exactly as in [M, (13)], the convex tangent plane at the old polygon and evaluation at the new support points with the old normals give

```math
|H_q(y_{qp})|\le e^{-D(3L)-c_0E'/2}
          +C(|F(x)|^2+|F'(x)|^2+|G(y)|^2+|G'(y)|^2),               \tag{17}
```

with the actual x,y in (11). In fact (8) controls all the other contacts, including derivatives by Cauchy at cost $`e^{O(L_2)}`$, and (7) absorbs the reading error. Uniform bounded Hessians of the edge values give the quadratic remainder.

We spell out the interpolation convention. For $`B_0=\exp h_0(t)`$, or within a factor two thereof, if F,G at the samples have Cauchy disks of radii at least $`e^{-C Q}`$ in their respective arguments with bounds $`C B_0`$, the right side of (17) is at most $`B_0 e^{-c\min(A,E')}`$, by (8),(16). The interpolant through the $`n+1`$ p values in (10) costs $`e^{O(n^2)}`$ on any bounded target disk, by (11). This applies in y and also in $`w=y/Y_q-1`$, where the separations only improve. Taking $`\eta`$ small enough in (10) makes the interpolant at most $`B_0 e^{-C_2 n^2}`$ for any required fixed $`C_2`$. For concentric disks of radii $`r_1\ll r_0`$ with nodes at distance $`o(r_1)`$ from center, the remainder costs at most $`C(3r_1/r_0)^{n+1}`$ times the outer bound by [T, (13)].

First,

```math
(h_0)'_+(-5\lambda Q/2)\ge c_* n             \tag{18}
```

for a fixed positive $`c_*`$. This is the three-graph argument of [M, Lemma 4]. To check the changes of scale, let $`B_0=\exp h_0(-5\lambda Q/2)`$. Use the three reserve q's in (9) with graphs $`g_i`$, interpolating between y radii $`\beta\mu^{3Q}`$ and $`\beta\mu^{7Q/2}`$. Equation (11) gives the sample and Cauchy disk bounds above. Our nodes are $`o(\beta\mu^{7Q/2})`$ since $`n\ge\Lambda Q`$ with $`\Lambda`$ sufficiently large. Interpolation gives, with $`T_0(x,y)=W(x,y)F(x)`$,

```math
|T_0(g_i(y),y)+G(y)|\le B_0 e^{-c_3 n Q}
                            \quad (|y|\le\beta\mu^{7Q/2}).
```

Here $`c_3>0`$ need not depend on K once K is large.

If (18) fails, at $`r_1=\alpha^2\mu^{4Q}`$ convexity gives $`\exp h_0(\log r_1)\ge B_0 e^{-c_3 nQ/4}`$, choosing $`c_*`$ small. If G supplies this maximum, $`|g_1(y)|<r_1`$ on $`|y|\le\beta r_1`$; hence in either case $`B_F=\max_{|x|\le r_1}|F|\ge B_0 e^{-c_3 nQ/3}`$. The slope bound gives $`|F|\le2B_F`$ up to radius $`r_1(1+Q^{-5})`$. Take a maximizing $`x_0`$ and invert $`g_1(y_0)=x_0`$ with $`y_0=O(r_1/\alpha)`$, by (11) and Rouché. On a disk at $`y_0`$ of radius $`\rho_1=c r_1/(\alpha Q^5)`$ we have $`|F(g_1(y))|\ge B_F/2`$ by Cauchy. The three abscissae have diameter $`O(\mu^{KQ})`$ and mutual distances at least $`\mu^{(K+3)Q}`$: at zero use $`g_i(0)=X_q+O(\alpha^2|X_q|)`$, and pair differences change by $`O(|y|\mu^{\min(q,q')})`$, negligible since $`\sigma\le Q/100`$.

First and second divided differences cancel the common G and give

```math
|(T_0)_x(g_1(y),y)|+|(T_0)_{xx}(g_1(y),y)|
        \le B_F(e^{-c_3 nQ/2}+e^{C Q}\mu^{KQ}).
```

Indeed the inverse separations cost $`O(\mu^{-2(K+3)Q})`$; the replacement by derivatives divided by factorials costs the diameter times a Cauchy bound for the next derivative. Differentiate the first estimate along the graph on the half disk and subtract $`g_1'(T_0)_{xx}`$. Using
$`(T_0)_{xy}-(T_0)_x\partial_y\log W=T_0\partial_x\partial_y\log W`$
bounds (12) there by $`e^{-c_3 nQ/3}+e^{C'Q}\mu^{KQ}`$. But (12) and Cauchy force a maximum at least $`c\rho_1^J\ge e^{-C''Q}`$. Taking K large proves (18). The constants multiplying Q in these exponents do not require K, since $`m\le Q/100`$ and all polynomial costs are $`e^{o(Q)}`$.

For each main q put $`t_q=\log|X_q|`$; the intervals $`[t_q-3,t_q+3]`$ are disjoint by fixed large spacing and lie between $`-5\lambda Q/2`$ and $`-\lambda Q/2`$. Let

```math
J_i=1+(f_i)'_+(t_q+3)-(f_i)'_-(t_q-3).
```

We show $`\max J_i\ge c n`$ on at least $`c'Q`$ intervals. The slope bound then gives (15).

For the argument write

```math
B_1^*=\max_{|z|\le1}|F(X_q z)|,\quad
      B_2^*=\max_{|z|\le1}|G(Y_q z)|,\qquad B_*=\max(B_1^*,B_2^*),
```

and normalize these two functions to maximum one, calling the results $`\varphi_1,\varphi_2`$. By (11) the shift from $`t_q`$ in the second log maximum is exponentially small in Q and costs $`o(1)`$ in value, even at a corner. With $`d_i`$ a nearest integer to the right slope at $`t_q`$, convexity gives

```math
|\psi_i(z)|=|z^{-d_i}\varphi_i(z)|\le e^{J_i+1}
                                  \quad(e^{-1}\le|z|\le e).         \tag{19}
```

Two consequences from [M, §6] are useful. If $`\psi_i`$ is at most $`e^{-c m n}`$ on a disk at 1 of radius $`e^{-C m}`$, then $`J_i\ge c'n`$, by three circles to a fixed disk and then a chain in the annulus to the unit circle, where the maximum is one. This propagation retains weight at least $`c''/m`$ for the small bound. The same conclusion holds for

```math
z^{l-d_i}\varphi_i^{(l)}(z)/(d_i)_l,\qquad
            l\asymp n,\quad l\le d_i/10,
```

with falling factorial. Indeed assume $`J_i+1\le d_i/20`$, else done. In (19) the kth coefficient of $`\varphi_i`$ is bounded by $`e^{J_i+1-|k-d_i|}`$. Its multiplier $`(k)_l/(d_i)_l`$ is at most $`e^{2l(k-d_i)_+/d_i}`$ and is at least $`e^{-C(J_i+1)}`$ when $`|k-d_i|\le2(J_i+1)+5`$. The coefficients outside this range have total modulus below half. Hence on the unit circle the normalized derivative reaches at least $`e^{-C'(J_i+1)}`$, while throughout the half annulus it is bounded by $`e^{J_i+O(1)}`$. This proves the assertion by the same propagation.

Suppose $`J_1,J_2\le n`$, else done. Set

```math
X(w)=g_q(Y_q(1+w))/X_q,\quad W_q(w)=W(X_q X(w),Y_q(1+w)).
```

Then $`X(0)=1,\ |X'(0)|\asymp\alpha^2,\ |X(w)-1|\le C\alpha^2|w|`$ on $`|w|\le\alpha^{-1}`$, by (11); the image of $`|w|\le\alpha^{1/2}`$ contains $`|z-1|\le c\alpha^{5/2}`$ by Rouché. The w nodes have size at most $`e^{-\lambda n+O(Q)}=o(\alpha^{1/2})`$. Interpolate from radius $`\alpha^{1/4}`$ to radius $`\alpha^{1/2}`$. The outer bound is $`C B_*`$ by the slope bound $`O_s(Q^3)`$, since $`\alpha`$ is smaller than every power of Q. Cauchy disks at the nodes can have radii $`c |X_q|\alpha^{1/4}`$ and $`c |Y_q|\alpha^{1/4}`$ respectively with these same bounds. Thus

```math
|B_1^* W_q(w)\varphi_1(X(w))+B_2^*\varphi_2(1+w)|
                 \le B_* e^{-\lambda mn/6}\quad(|w|\le\alpha^{1/2}).
                                                                         \tag{20}
```

Also $`W_q(w)\varphi_1(X(w))`$ is bounded by a fixed constant on $`|w|\le\alpha^{-1}`$, by its displacement and the slope bound.

Choose $`l=\lfloor\gamma n\rfloor`$ with small fixed $`\gamma<\min(1/100,c_*/100)`$. If $`|\log(B_1^*/B_2^*)|\ge \lambda m l/10`$, subtract the smaller term in (20) and use the image estimate or the direct disk at 1. Division by the larger monomial costs $`e^{o(1)}`$. Hence (19) forces the claimed charge.

For the other indices $`|f_1(t_q)-f_2(t_q)|\le\lambda m l/10+o(1)`$. Apart from at most $`C(m+1)`$ such indices we have $`d_2\ge 10l`$. Indeed where the right slope of $`f_2`$ is less than $`10l+1`$, an initial interval by convexity, (18) forces the right slope of $`f_1`$ to be at least $`c_*n`$. Thus the difference is increasing with speed at least $`c_*n/2`$. The exceptional count is a small fraction of the main range by taking $`D_*`$ sufficiently large. This step does not require $`m=o(Q)`$.

At each remaining index Taylor truncate $`W_q\varphi_1(X)`$ below degree l. On the inner disk its tail is at most $`C\alpha^{3l/2}`$. Equation (20) then approximates $`\varphi_2(1+w)`$ there by a polynomial of degree below l within $`e^{-\lambda ml}`$. On the concentric half disk the normalized lth derivative in (19) is at most

```math
e^{-\lambda ml+o(1)}
                \frac{l!}{(d_2)_l}(2\alpha^{-1/2})^l
                            \le e^{-\lambda ml/3}.
```

This proves the claimed charge, and (15) follows by summation. This completes the induction.

All spacings and ratios can be chosen successively: first the prefix spacings and $`D_j`$'s, then the q spacing and K for (18), then $`D_*`$ large for separation and the exceptional count, then $`D_{**}`$ for the fixed large ratio $`n/Q`$. The constants in (18) are uniform once $`m+\sigma\le Q/100`$ and $`n/Q`$ is sufficiently large. Take $`\eta`$ small in (10); (8) still guarantees the ratio. Finally decrease $`\varepsilon`$ in (7).

### 7. Inverting the budgets

Take a large fixed $`C`$ covering all costs in Lemma 2. We need an L with

```math
Z\le N/C,\qquad L Z\le H/C,\qquad
                P\le B/C,\qquad P Z\le T/C^2,
```

and $`Z\gtrsim X`$. The true discrepancies for a common transcript are at most $`2e^{-H}`$, absorbed by increasing C. Use target $`z=\epsilon X`$ with sufficiently small fixed $`\epsilon>0`$, and set

```math
b=\min(B/C,\ T/(C^2 z)).
```

For $`1\le L\le b`$, the product in (5) is

```math
Z=\min_{0\le j\le s} L^{q_j-1} b^j .           \tag{21}
```

Indeed each factor is the smaller of b and its unrestricted value, and once saturated all later factors stay saturated. By (1), $`z\le b^s`$. The product is continuous and reaches z for some $`L\le b`$ (for $`b=\infty`$ use the unrestricted product). It reaches z by $`L=H/(Cz)`$ if that value lies below b: precisely the inequalities needed in (21) are

```math
z\le (H/C)^{1-1/q_j} b^{j/q_j},
```

all ensured by (1) after reducing $`\epsilon`$. Use the first such L, which tends to infinity since $`z\le L^{2^s-1}`$. We have all four bounds.

Lemma 2 gives $`D(3L)\ge cE`$. By a chord to a fixed outer disk and propagation by finitely many fixed disks around the real circle, the real sup norm of u is at most $`e^{-c' E/L}=e^{-c' z}`$. This norm is Hausdorff distance. With §2 this proves the theorem. $`\square`$
