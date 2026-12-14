# The precision of finitely many visits to an analytic scatterer
## Two local growth curves and a mixed derivative of the reflection weights

*Research draft. Proposed proof, not externally reviewed or formalized.*

> **导读**　两座凸障碍物的位置和形状已知。第三座也是解析的，位于指定一侧。允许每条周期轨道碰第三座至多 s 次；N 条轨道的周长各测到 $`e^{-H}`$ 的绝对精度，可以保证恢复多少位形状？答案是 $`\Theta_s\big(\min(N,H^{1-2^{-s}})\big)`$。
> 这里 s 是任意固定的正整数。测量清单可以预先开好，不需要见到测量结果再挑下一条。
>
> 本文接上前三档。一个难点是同一次测量中的两个接触点可以相互抵消。我们把两点周围的最大模分别画成凸曲线。两条曲线靠得很近时，变化慢的那一项在适当坐标下几乎是个低次多项式；把另一项求高阶导数后，仍能按原来的凸曲线收费。为使这种比较起步，还需排除两条曲线都平坦的情形。这里真正用到了反射几何：两个法向权重之比不能分离成两个单变量因子。

### 1. Result

We use two earlier notes:
- [V, One visit or two: the precision of a static billiard measurement](one-visit-or-two-the-precision-of-a-static-billiard-measurement.md).
- [T, Three visits to an unknown analytic scatterer](three-visits-to-an-unknown-analytic-scatterer.md).

The first two planar obstacles are known disjoint compact convex bodies with real analytic boundary of positive curvature. The unknown third body D has the same regularity and stays in a fixed compact subset of the region lying on no line meeting both known bodies, on a specified side of the line of their closest points. Its support function h is holomorphic with a fixed bound on a fixed strip about the real axis, with $`h+h''`$ bounded below by a fixed positive constant on the real axis. For lower bounds assume a member with strict margins as in [V].

Let $`\mathcal W_s`$ consist of cyclic words in the three labels with unequal successive letters (including the join) and at most s occurrences of 3, counting repetitions. Let $`\mathcal U_s`$ consist of concatenations of one through s blocks

```math
w_j=3(12)^{j-1}1,\qquad j\ge1.
```

Write $`L_D`$ for periodic length on the table. The ambiguity $`\mathcal E(\mathcal V;N,H)`$ is the smallest worst-case Hausdorff distance between admissible pairs whose lengths on a chosen list of at most N words of $`\mathcal V`$ differ by at most $`e^{-H}`$ on each word; use infimum and supremum. Either budget may be infinite.

**Theorem 1.** For every fixed positive integer s, with $`T_s=\min(N,H^{1-2^{-s}})`$ large enough and finite,

```math
e^{-C T_s}\le \mathcal E(\mathcal W_s;N,H)
          \le\mathcal E(\mathcal U_s;N,H)\le e^{-c T_s}.              \tag{1}
```

Constants may depend on s and the fixed data. The upper estimate uses nonadaptive lists. The lower estimate holds also in the bounded-noise adaptive formulation of [V, §6].

The lower estimate for every s is already in [V, (20)–(23)]. The upper estimates through s equal to three are in [V] and [T]. We prove the upper estimate for all further s. This is a static measurement with two known bodies, not a rigidity theorem with three unknown ones.

All logarithms are natural. Write $`\mu=e^{-\lambda}\in(0,1)`$ for the multiplier of the closest orbit of the known pair in two collisions. Put $`u=\widetilde h-h`$. All centers, angles and weights below refer to the first of the two compared tables. Constants in estimates may vary between occurrences.

### 2. The induction and the list

Let M be a large positive integer, and in the inductive step $`s\ge4`$ put

```math
R_j=M^{2^{j-1}}\ (1\le j\le s),\qquad
 R=R_{s-1},\quad S=R_s=R^2.
```

We prove the following local version, using at most $`C_s S^2/M`$ marks of $`\mathcal U_s`$, with required length precision $`e^{-C_s S^2}`$:

```math
\sup_{|\zeta|\le\mu^{D_s M}}|u(\theta_*+\zeta)|
                                      \le e^{-c_s S^2}.              \tag{2}
```

Here $`\theta_*`$ is the minimizing normal angle for the infinite free arm f in [T, §§2–3]. The supremum is on a complex disk. From (2), interpolation of the log maximum to a small fixed disk and then a fixed number of three-circle steps around the circle give $`\|u\|_\infty\le e^{-c_s' S^2/M}`$ on the real axis. This is Hausdorff distance. Taking M a sufficiently small constant times $`T_s^{1/(2^s-1)}`$, rounded down, proves (1).

Here and below we use one elementary merging rule. Suppose $`L`$ is large, $`E/L^2\to\infty`$, $`\asymp L`$ centers are within $`e^{-cL}`$ of a point, with mutual distances at least $`e^{-CL}`$, and u is bounded by $`e^{-c'E}`$ on disks of radii $`e^{-C'L^2}`$ about them. Then on a disk of radius $`e^{-c''L}`$ about the point the bound is $`e^{-c'''E}`$, for some positive constants. Indeed take $`\lfloor\epsilon E/L^2\rfloor`$ equally spaced real nodes in each disk. In our applications E is polynomially bounded in L. The sum of positive inverse log distances (that is, $`\sum_{j\ne i}\log^+(1/|\xi_i-\xi_j|)`$) at any node is at most $`C_1\epsilon E`$, including all own-cluster costs. Use [T, (13)] in a fixed disk and take $`\epsilon`$ small. The total degree is comparable to $`\epsilon E/L`$ and the remainder gains an exponent of order $`\epsilon E`$.

For $`s=3`$, (2) follows by this rule from [T, (6),(21)] with $`L=M,E=M^8`$. For the next step first include the list for $`s-1`$ with parameter $`M^2`$ in place of M. This gives

```math
|u|\le e^{-c S^2}\quad
                \text{on }|\theta-\theta_*|\le\mu^{D_{s-1}R_2}.      \tag{3}
```

Also use the double marks $`w_mw_j`$ for $`M\le m\le2M`$ and $`j\in[S,2S]\cup\{3S,3S+1\}`$. As in [T, (11)–(12)], with its proof using only this row for the first bound,

```math
|u|\le e^{-c S^2}\quad
                \text{on }|\theta-\theta_m|\le\mu^{3S},              \tag{4}
```

where $`\theta_m`$ minimizes $`f+f_m`$ on D. In particular, the centers have
$`\theta_m=\theta_*+c_D\mu^m+O(m\mu^{2m})`$, $`c\le |c_D|\le C`$.

Use s-visit words in the following cyclic order of gaps:

```math
B\xrightarrow{m} A\xrightarrow{k_2} C_2
             \xrightarrow{k_3}\cdots\xrightarrow{k_{s-2}} C_{s-2}
             \xrightarrow{q} C_{s-1}\xrightarrow{p} B .              \tag{5}
```

Here a gap j means the intervening letters in $`w_j`$. Fix $`L>D_{s-1}+10`$. Take

```math
\begin{split}
       & M\le m\le2M,\qquad L R_j\le k_j\le(L+1)R_j
                         \quad (2\le j\le s-2),\\
       & q\in[R,2R]\cup\{KR,(K+1)R,(K+2)R\},\\
       & R\log M\le p\le 2S.
 \end{split}                                                        \tag{6}
```

K is a sufficiently large fixed integer chosen below. All indices are integers. The number of marks, including (3)–(4), is $`O_s(\prod_j R_j)=O_s(S^2/M)`$. The constant in the required precision can be enlarged to pay for all earlier lists.

### 3. The two contacts at the short edge

Use the symmetric two-ended cost $`V_j`$ of [T, (2)–(5)] after subtracting the constant for the repeated closest orbit. For exterior endpoints $`z,z'`$ it has the uniform analytic expansion

```math
V_j(z,z')= f(z)+f(z')-\mu^j b(z)b(z')+O(j\mu^{2j}),\quad
        b\ne0,\quad db\ne0,\quad db(\nabla f)=0,\quad|\nabla f|=1.   \tag{7}
```

Here b denotes B in [T], not its square. The endpoint gradients of a gap p can be evaluated by a common free analytic parameter $`\rho`$, with values $`\rho_p=\mu^p(1+O(p\mu^p))`$ at the actual endpoints. At zero they are the gradients of f, with first derivatives $`-b(z')\nabla b(z)`$ and its transpose. For an infinite gap use the two separated f terms. All radii needed in this proof can be chosen uniformly, possibly decreasing them finitely many times. This follows either from (7) and the uniform implicit function estimates, or from compactness on smaller strips.

Use normal angle coordinates on D, $`Z(t)=h(t)n(t)+h'(t)n'(t)`$, $`n(t)=(\cos t,\sin t)`$. In (5) let $`a,b_0`$ be the normal angles at A and B with $`q=p=\infty`$; they depend on the prefix ending with $`k_{s-2}`$. The two angles relative to those centers will be denoted by x,y. Set

```math
\alpha=\mu^m,\qquad \sigma=k_2+\cdots+k_{s-2}.
```

Thus $`\sigma=O(\sqrt R)`$ and $`\alpha=\exp(-\Theta(M))`$.

**Lemma 2.** Both $`a,b_0`$ are within $`C\mu^{k_2}`$ of $`\theta_m`$. For a fixed q, write $`X_q,Y_q`$ for the x,y at $`p=\infty`$. There is a common $`\beta\asymp\alpha,\ \beta>0`$, such that

```math
|X_q|\asymp\mu^{q+\sigma},\qquad
      |Y_q|=\beta |X_q|(1+O(|X_q|/\alpha)).                         \tag{8}
```

There are analytic functions $`x=g_q(y)`$ on a fixed disk, with

```math
g_q(Y_q)=X_q,\qquad c\alpha\le |g_q'|\le C\alpha,\qquad
                 \|g_q-g_\infty\|\le C\mu^q.                        \tag{9}
```

For the actual marks the relative angles are $`x=g_q(y_{qp})`$ and
$`y_{qp}=Y_q+d_q\mu^p+O(p\mu^{2p})`$, $`c\le |d_q|\le C`$, with $`d_q`$ independent of p. All other angles on these marks are within $`C\mu^{k_2}`$ of $`\theta_*`$.

For merging we also use the following prefix version of (8). Starting with all gaps after m infinite and making $`k_2,\ldots,k_i`$ finite in order, the new A angle differs from the preceding one in absolute value by a quantity comparable to $`\mu^{k_2+\cdots+k_i}`$.

**Proof.** The tangential equations at all vertices are obtained by summing the two incident endpoint derivatives, dotted with $`Z'`$. At infinite lengths they decouple into derivatives of $`2f\circ Z`$, with a common simple zero at $`\theta_*`$ and positive derivative there. The true minimizing angles are on this branch by uniqueness in the limit. With only m finite, A and B both have angle $`\theta_m`$. Uniform analytic implicit solution gives the stated proximity estimates. A finite edge j contributes an off-diagonal derivative comparable in modulus to $`\mu^j`$, with leading coefficient the negative product of the two derivatives of $`b\circ Z`$, both bounded away from zero by (7). Diagonal entries remain bounded above and below.

When one adds a gap j to the open path, leaving the closing gap infinite, the old last vertex gets direct forcing comparable to $`\mu^j`$, by the first-order term of (7); the new vertex was uncoupled. In the old path matrix, the inverse entry from the old last vertex to A is comparable in modulus to the product of the off-diagonal sizes on that subpath. Indeed the cofactor is their product times the determinants of the unused end blocks, which are uniformly invertible. The Taylor error in this linear response is $`O(\mu^{2j})`$ if using the actual gradient perturbation as forcing. This is negligible even compared with the response at A, since the sum of preceding lengths is $`o(j)`$. This proves both the prefix assertion and the first part of (8). While p is infinite the B equation involves only A and B, independently of q. It gives $`y=T(x)`$, $`T(0)=0,\ |T'(0)|=\beta\asymp\alpha`$, proving the rest.

Now insert the free parameter for p. The derivative of y in $`\rho`$ at zero has modulus bounded above and below, since the direct forcing there is bounded away from zero, and the matrix tends to a diagonal one. Invert to obtain $`g_q`$. The estimate against $`g_\infty`$ follows from a perturbation of size $`O(\mu^q)`$ before and after this inversion. For $`q=\infty`$ the A end is attached only to B and the open prefix. Fixing y leaves that part independent of the free parameter. Its A response to y is the product of the AB mixed derivative and a diagonal inverse entry, up to sign. Dividing by $`\alpha`$ gives a uniformly bounded analytic function nonzero uniformly at zero, hence bounded away from zero on a smaller disk. Cauchy's estimate transfers this to all q. Substitution of the true parameter gives the stated expansion. $`\square`$

We next use that the **ratio of the two weights is not separable**. Write

```math
\begin{split}
 C_m(t,z)&=-\nabla_1 V_m(Z(t),Z(z))\cdot n(t),\\
              W(x,y)&=\frac{C_m(a+x,b_0+y)}{C_m(b_0+y,a+x)} .
 \end{split}
```

On the actual marks the two length-gradient magnitudes have ratio W: at each vertex reflection makes the two incident unit directions have equal normal component. This removes the other vertices from the weights. Near the two centers W and its reciprocal are bounded and holomorphic.

**Lemma 3.** There are fixed $`J,c>0`$, with J integral, such that

```math
D_q(y)=\alpha^{-1}(\partial_x\partial_y\log W)(g_q(y),y)      \tag{10}
```

is uniformly bounded and analytic on a fixed disk, with some derivative at zero of order at most J having modulus at least c. The assertion also holds for $`y=o(1)`$ in place of zero with a smaller c.

**Proof.** Write $`B(t)=b(Z(t))`$ and

```math
K_0(t)=\frac{\nabla b(Z(t))\cdot n(t)}
                            {\nabla f(Z(t))\cdot n(t)} .
```

By (7) the first coupled term of $`\log C_m(t,z)`$ is
$`-\alpha K_0(t) B(z)`$, with error $`O(m\alpha^2)`$. Along any convergent subsequence of tables, $`a,b_0\to\theta_*`$ of the limit and $`g_q\to0`$. Thus the limiting function in (10), with $`t=\theta_*, z=\theta_*+y`$, is

```math
B'(t)K_0'(z)-K_0'(t)B'(z).
```

Here $`B'(t)\ne0`$. Vanishing identically would give an affine relation between $`K_0`$ and B. Multiplying by the denominator extends the identity around the whole real boundary by analyticity. At a maximum and a minimum of $`f\circ Z`$ the unit gradient is respectively the outward and inward normal (at a minimum the sign also follows from the external minimizing ray, as in [T]). In fact at a minimum convexity and the position of the minimum on the body give the inward sign, and at a maximum the opposite sign follows by comparing with the interior along the normal. Thus the denominator has a zero. There the numerator cannot vanish, by (7) in the plane. This contradiction and compactness on smaller strips give the finite uniform J and c. The last assertion follows by Cauchy's estimates. $`\square`$

### 4. Reduction to two holomorphic functions

Fix m. Choose a constant $`D_0>L+4`$, and set

```math
A_0=-\log\sup_{|z|\le\mu^{D_0R_2}}|u(\theta_m+z)|.
```

We exclude the identically zero case. Our goal is $`A_0\ge c S^2`$. We may suppose $`A_0\le S^2`$. The chord from (4) to a fixed outer circle gives

```math
c R_2 S\le A_0\le S^2,\qquad
            P=\lfloor\delta\sqrt{A_0}\rfloor,\qquad
            P\gg R\log M,\quad P\le S.                              \tag{11}
```

Here and below the ratio in $`P\gg R\log M`$ tends to infinity. Take $`\delta>0`$ sufficiently small depending only on fixed data. This choice merely selects samples already on the list. In particular $`P\le p\le2P`$ is allowed. The other chord, from radius $`\mu^{D_0R_2}`$ to a fixed outer circle, shows that u is at most $`e^{-c A_0}`$ on the disk of radius $`C\mu^{L R_2}`$ about $`\theta_m`$, for any fixed C.

Fix a prefix as in Lemma 2, and put

```math
F(x)=u(a+x),\quad G(y)=u(b_0+y),\qquad
             H_q(y)=W(g_q(y),y) F(g_q(y))+G(y).                      \tag{12}
```

Both F and G are bounded on uniform disks, and are at most $`e^{-c A_0}`$ on $`|x|,|y|\le\mu^{L R_2}`$. At each of our samples with $`P\le p\le2P`$, the analogue of [T, (14)] gives

```math
|H_q(y_{qp})|\le e^{-c_0 S^2}
       +C\big(|F(x)|^2+|F'(x)|^2+|G(y)|^2+|G'(y)|^2\big)            \tag{13}
```

at its actual x,y. Indeed the convex tangent plane at the old minimizing polygon gives one bound on the new length, and substitution of the new support points with the old normals gives the other, with quadratic remainder by (7). The contributions of the other visits are absorbed using (3), including first derivatives by Cauchy, since $`L>D_{s-1}+10`$. Divide by the B weight, bounded below.

Here is our interpolation convention. If on an outer y disk about $`Y_q`$ or about zero the two terms in (12) are bounded by $`C B_0`$, and at the samples F,G have Cauchy disks in their own variables of radii at least $`e^{-C R}`$ with those bounds, then (13) gives

```math
|H_q(y_{qp})|\le B_0 e^{-c_1 A_0}                 \tag{14}
```

provided $`e^{-2\eta PS}\le B_0\le e^{-c A_0}`$ for sufficiently small fixed $`\eta>0`$. Indeed $`PS\le S^2`$, $`A_0/R\to\infty`$, and $`\eta`$ can be taken much smaller than $`c_0`$. We use the same statement when $`B_0`$ is the maximum on slightly smaller radii, checking the enlarged bounds. The interpolant through these $`P+1`$ samples is at most $`B_0e^{-c_2 A_0}`$ on the outer disk: the product of inverse node separations costs $`e^{O(P^2)}`$ by Lemma 2, absorbed by taking $`\delta`$ small. For a concentric disk of radius r with outer radius $`r_0`$, provided the nodes are at distances $`o(r)`$ from the center and $`r/r_0=o(1)`$, the Cauchy remainder is at most $`C B_0(3r/r_0)^{P+1}`$. These are just the two parts of [T, (13)], retaining the radii in the second part.

### 5. An initial lower bound for growth

Use the log maxima

```math
\begin{split}
 f_1(t)&=\log\max_{|x|\le e^t}|F(x)|,\qquad
 f_2(t)=\log\max_{|y|\le\beta e^t}|G(y)|,\\
                         h_1(t)&=\max(f_1(t),f_2(t)).
 \end{split}                                                        \tag{15}
```

These are convex and nondecreasing. We will prove

```math
h_1(-6\lambda R)\le-\eta PS               \tag{16}
```

for a fixed $`\eta>0`$ small enough. Suppose the opposite. On $`-5\lambda R\le t\le-\lambda R/2`$, the slopes of $`h_1`$ are at most $`C\eta PR`$, by the chord to a fixed outer radius and $`S=R^2`$. The same bound holds for both functions

```math
f_i^*(t)=\max(f_i(t),-3\eta PS).
```

In particular all these slopes are $`O(R^3)`$, and $`h_1\ge-\eta PS`$ throughout.

**Lemma 4.** For the choice of K in (6) large enough, under this supposition the right derivative of $`h_1`$ at $`t_0=-(5/2)\lambda R`$ is at least $`c_* P`$, where $`c_*>0`$ is fixed independently of $`\eta`$.

**Proof.** Put $`B_0=\exp h_1(t_0)`$. Take the three reserve indices $`q=KR,(K+1)R,(K+2)R`$ and denote their functions in (9) by $`g_1,g_2,g_3`$ in that order. For these indices use the outer disk $`|y|\le\beta\mu^{3R}`$. By (8)–(9), $`|g_i(y)|<\mu^{(5/2)R}/2`$ for large M, and at all samples the Cauchy disks in §4 are available. The nodes are $`o(\beta\mu^{(7/2)R})`$ from zero, since $`P/R\to\infty`$. Thus (14) and interpolation give simultaneously

```math
|T(g_i(y),y)+G(y)|\le B_0 e^{-c_3 PR},\qquad
       |y|\le\beta\mu^{(7/2)R},\qquad T(x,y)=W(x,y)F(x),             \tag{17}
```

since $`A_0/(PR)\to\infty`$. The positive $`c_3`$ need not depend on K once K is large.

Suppose the right derivative is less than $`c_*P`$. At $`r=\alpha^2\mu^{4R}`$, convexity gives $`\exp h_1(\log r)\ge B_0 e^{-c_3PR/4}`$ upon decreasing $`c_*`$. Write $`B_F=\max_{|x|\le r}|F(x)|`$. If G supplies that joint maximum, (17) on $`|y|\le\beta r`$, where $`|g_1(y)|<r`$, gives the same lower bound for $`C B_F`$, after adjusting C. Thus

```math
B_F\ge B_0 e^{-c_3PR/3}.                     \tag{18}
```

On $`|x|\le r(1+R^{-5})`$ we have $`|F|\le2B_F`$: the upper slope bound for $`f_1`$ here follows directly from (18) by the chord to a fixed radius, and is $`O(R^3)`$, even if the floor in $`f_1^*`$ is active.

Take $`x_0`$ on $`|x|=r`$ with $`|F(x_0)|=B_F`$. There is a $`y_0=O(r/\alpha)`$ with $`g_1(y_0)=x_0`$, by (8)–(9) and Rouché's theorem, using the uniform second derivative bound and $`r=o(\alpha^2)`$. On a disk about $`y_0`$ of radius $`\rho=c r/(\alpha R^5)`$ we have $`|g_1(y)-x_0|\le rR^{-5}/4`$ by (9); we work also on its concentric half and quarter disks. On the first disk, $`|F(g_1(y))|\ge B_F/2`$ by Cauchy upon taking c small.

The three abscissae $`x_i=g_i(y)`$ are mutually separated there by at least $`\mu^{(K+3)R}`$ and have diameter $`O(\mu^{KR})`$. At zero this follows from $`g_i(0)=X_q+O(\alpha^2|X_q|)`$ and (8). On the disk, the perturbation of each pair difference from its value at zero is $`O(|y|\mu^{\min(q,q')})`$, by (9) and Cauchy, negligible since $`\sigma=o(R)`$. In particular all lie within $`rR^{-5}/2`$ of $`x_0`$.

Take first and second divided differences in x of the three values in (17). The common G cancels. Taylor's formula for divided differences then gives

```math
|T_x(x_1,y)|+|T_{xx}(x_1,y)|
        \le B_F\big(e^{-c_3PR/2}+e^{C R}\mu^{KR}\big).              \tag{19}
```

For clarity, the errors from (17) cost at most $`C\mu^{-2(K+3)R}`$, absorbed by (18) for fixed K. First and second divided differences differ from the corresponding derivatives divided by factorials by at most the diameter times a constant times the maximum of the next derivative, bounded using the x disk above. Equivalently integrate the derivatives on the segment and triangle of the nodes. Thus C in the second term is independent of K.

Differentiate the first expression in (19) along $`x=g_1(y)`$ by Cauchy on the half disk. Subtract $`g_1' T_{xx}`$ to estimate $`T_{xy}`$. Since

```math
T_{xy}-T_x\,\partial_y\log W=T\,\partial_x\partial_y\log W,
```

we obtain on that half disk

```math
|D_q(y)|\le e^{-c_3 PR/3}+e^{C'R}\mu^{KR}
                                   \qquad(q=KR).
```

Here we divided by $`\alpha`$ and by $`|T|\ge c B_F`$; $`C'`$ is independent of K. But Lemma 3 at $`y_0`$ gives a lower bound $`c'\rho^J\ge e^{-C''R}`$ for the maximum on the same disk. Take K large, a contradiction. This proves the lemma. $`\square`$

### 6. Annuli and a derivative of growing order

We record the analytic estimates used to count the main q indices. The point is to estimate a high derivative on an annulus **without** a fixed exponential loss in its order.

Let $`\varphi`$ be holomorphic on $`|z|\le e`$, with maximum one on the unit circle. Suppose, for an integer D and $`J_0\ge1`$,

```math
|\varphi(z)|\le e^{J_0}|z|^D
                               \qquad (e^{-1}\le |z|\le e).         \tag{20}
```

These are the usual estimates after dividing by the maximum and rounding a supporting slope, as in [T, §7]. If $`D=O(R^3)`$ and $`\log|\varphi|\le-c m L_0`$ on $`|z-1|\le e^{-C m}`$, then $`J_0\ge c' L_0-O(1)`$. Indeed divide by $`z^D`$, which costs $`o(1)`$ there. Propagate to the whole circle by three circles: first use radii $`e^{-C m},1/32,1/8`$ at 1, then a bounded number of overlapping disk steps of fixed radii inside $`e^{-1/2}<|z|<e^{1/2}`$. The tiny disk has final weight at least $`c''/m`$. We use $`m/\log R\to\infty`$.

**Lemma 5.** Suppose (20) holds with $`D\to\infty,\ D=O(R^3)`$. Let the integer l satisfy $`1\le l\le D/10`$. If

```math
\log|\varphi^{(l)}(z)|\le -c m l
                                      \quad(|z-1|\le e^{-C m}),     \tag{21}
```

then $`J_0\ge c' l-O(1)`$.

**Proof.** We may assume $`J_0\le D/20`$. Write $`\varphi(z)=\sum a_k z^k`$, so $`|a_k|\le e^{J_0-|k-D|}`$ by the two boundary circles. With $`(k)_l=k(k-1)\cdots(k-l+1)`$, set

```math
U(z)=z^{l-D}\varphi^{(l)}(z)/(D)_l.
```

For $`k\ge l`$, the multiplier $`(k)_l/(D)_l`$ is at most
$`\exp(2l(k-D)_+/D)`$. Hence $`|U|\le C e^{J_0}`$ on the half annulus $`e^{-1/2}\le|z|\le e^{1/2}`$. On the unit circle, the terms of $`\varphi`$ with $`|k-D|>2J_0+5`$ total less than half in modulus. Some remaining coefficient therefore has modulus at least $`c/(J_0+1)`$. Its multiplier is at least $`e^{-C(J_0+1)}`$ by the product formula, so
$`\max_{|z|=1}|U(z)|\ge e^{-C'(J_0+1)}`$.
Condition (21) gives the same tiny-disk bound for U up to $`o(1)`$ in the logarithm. Use the preceding propagation argument for U. The two circle estimates imply the result. $`\square`$

### 7. Charging the main indices

Return to the supposition preceding Lemma 4. Keep an arithmetic progression in $`[R,2R]`$ of sufficiently large fixed spacing so that
$`t_q=\log|X_q|`$ have disjoint intervals $`[t_q-3,t_q+3]`$, by (8). All lie between $`t_0`$ and $`-\lambda R/2`$. For $`i=1,2`$ put

```math
J_{iq}= (f_i^*)'_+(t_q+3)-(f_i^*)'_-(t_q-3),\qquad
                     \Delta_q=f_1^*(t_q)-f_2^*(t_q).
```

The total of the nonnegative $`J_{iq}`$ is at most $`C\eta PR`$. We will show that, except at $`O(m+1)`$ indices, some $`J_{iq}\ge c_4 P`$, with constants independent of $`\eta`$. Since $`m=o(R)`$, this contradicts the supposition for small fixed $`\eta`$.

Write

```math
r_q=|X_q|,\quad r'_q=|Y_q|,\quad
   B_1=\max_{|x|\le r_q}|F(x)|,\quad B_2=\max_{|y|\le r'_q}|G(y)|,\quad
   B_0=\max(B_1,B_2).
```

The log shift $`\log(r'_q/(\beta r_q))`$ is exponentially small in R by (8), so it costs $`o(1)`$ on the floored log maxima. In particular $`B_0\ge e^{-2\eta PS}`$. Whenever a component is within a fixed multiple of $`mP`$ of the joint maximum in log scale, the floor is inactive on its entire interval of width six: the margin is of order $`\eta PS`$ and even the maximum slope there is $`O(\eta PR)`$. This applies also to the larger component alone if the smaller one is much lower. For any such component the normalized function

```math
F(X_q z)/B_1\quad\text{or}\quad G(Y_q z)/B_2
```

satisfies (20) with $`J_0=1+J_{iq}`$ and D a nearest integer to a supporting slope at its own log radius. Indeed the deviation from a supporting line at distance at most one is bounded by the slope increase across the indicated interval.

In the variable $`w=y/Y_q-1`$ the samples are at $`o(\alpha^j)`$ for any fixed j, because $`P/R\to\infty`$. Use (14) and interpolation about $`Y_q`$ with outer radius $`r'_q R^{-8}`$ and inner radius $`r'_q\alpha^{1/2}`$. On the outer disk $`|F(g_q(y))|,|G(y)|\le 2B_0`$, by (9) and the bounds on the floored slopes. Cauchy disks for F and G at the nodes of radii $`r_q R^{-8}/4`$ and $`r'_q R^{-8}/4`$ satisfy the same bounds. The floor costs nothing since $`B_0`$ exceeds it. Thus

```math
\begin{split}
   &|G(Y_q(1+w))+T_q(w)|\le B_0 e^{-\lambda mP/3}
                      &&(|w|\le\alpha^{1/2}),\\
   &T_q(w)=W(g_q(y),y)F(g_q(y)),\qquad y=Y_q(1+w).                    \tag{22}
 \end{split}
```

Here $`m\gg\log R`$, $`A_0/(mP)\to\infty`$. A useful asymmetry is that whenever the F component is within $`O(mP)`$ of the maximum,

```math
|T_q(w)|\le C B_1\qquad (|w|\le\alpha^{-1}).          \tag{23}
```

Indeed the displacement of $`g_q`$ from $`X_q`$ is at most $`C\alpha r_q`$ there, and $`\alpha R^3\to0`$.

Choose $`0<\gamma<\min(c_*/100,1/100)`$ and $`0<\nu<\lambda\gamma/20`$. These choices are independent of $`\eta`$.

**Case 1: $`|\Delta_q|\ge\nu mP`$.** The smaller component on the inner disk of (22) is bounded by $`C B_0e^{-\nu mP}`$, using the floored slopes, with or without active floor for that component. Thus the larger one has modulus at most $`B_0 e^{-c mP}`$ there. In the G case this directly gives the tiny disk of §6 for the normalized function. In the F case the image under $`g_q`$ contains a disk of radius $`c\alpha^{5/2} r_q`$ about $`X_q`$, by (8)–(9) and Rouché's theorem (the quadratic error is negligible). W is a unit with bounded inverse. In both cases §6 gives $`J_{iq}\ge cP`$ for the larger component.

**Case 2: $`|\Delta_q|<\nu mP`$ and $`f_2^*`$ has right slope at $`t_q-1`$ at least $`c_*P/4`$.** Use $`l=\lfloor\gamma P\rfloor`$. The slope D for the normalized G component is at least $`c_*P/4-1`$. On the inner disk the Taylor expansion of $`T_q`$ through degree $`l-1`$ has tail at most
$`C B_1\alpha^{3l/2}`$ by (23). We have $`B_1/B_2\le\exp(\nu mP+o(1))`$. Thus the normalized G function is within $`e^{-\lambda ml}`$ of a polynomial of degree less than l there, by (22), for all large M. On the concentric half disk, Cauchy bounds its derivative of order l by

```math
e^{-\lambda ml}\,l!\,(2\alpha^{-1/2})^l
                                       \le e^{-\lambda ml/3}.
```

Lemma 5 gives $`J_{2q}\ge cP`$. The falling factorial normalization in that lemma is what allows a derivative order proportional to P.

**Case 3: all other indices.** At any index with $`J_{2q}\ge c_*P/8`$ we are already done. At the rest the right slope of $`f_2^*`$ at $`t_q`$ is less than $`3c_*P/8`$. By Lemma 4 the right slope of $`f_1^*`$ there must be at least $`c_*P`$, since their maximum has at least this slope. Between the smallest and largest such $`t_q`$ the difference $`f_1^*-f_2^*`$ therefore increases at rate at least $`c_*P/2`$ by convexity of each function. Its values at the two ends lie between $`-\nu mP`$ and $`\nu mP`$. Hence at most $`O(m+1)`$ indices remain, as required.

This proves (16). All choices made in taking $`\eta`$ small were independent of the table and of the prefix. Note that the precision spent on polynomial interpolation in p was only of order $`P^2`$; the decay obtained in (16) has exponent of order $`PS`$, potentially much larger.

### 8. Merging the prefixes

The bound (16) implies in particular

```math
\sup_{|\zeta|\le\mu^{6R}}|u(a+\zeta)|\le e^{-\eta PS}
```

for every prefix ending in $`k_{s-2}`$. For fixed earlier indices, changing $`k_{s-2}`$ gives $`\asymp R_{s-2}`$ of these centers after thinning at a fixed spacing. Their distances from the preceding A center are comparable to $`\mu^{k_2+\cdots+k_{s-2}}`$, by Lemma 2. Thus all distances to the preceding center are at most $`e^{-cR_{s-2}}`$, and mutual distances after thinning at least $`e^{-CR_{s-2}}`$. Since $`R=R_{s-2}^2`$, the merging rule of §2 applies with $`E=PS`$. It gives a bound $`e^{-cPS}`$ on a disk of radius $`e^{-C R_{s-2}}`$ about the preceding A center.

Repeat for $`k_{s-3},\ldots,k_2`$, omitting empty ranges. In applying the rule the radius of the output disk can be taken to be $`\mu^{D_0 R_j}`$ at step j: all the centers are within $`C\mu^{L R_j}`$ and $`D_0>L+4`$. Constants may shrink at each of these fixed many steps. We obtain

```math
A_0\ge c P S\ge c'\sqrt{A_0}\,S .
```

So $`A_0\ge c''S^2`$, including the earlier case where it was already large. This conclusion holds for every m. A final merge over m, with $`E=S^2`$ and the separation following (4), proves (2), completing the induction and the proof. $`\square`$

The constants are not asserted to stay uniform as the number of visits grows. The argument uses the two known bodies twice in different ways: the free arms give the hierarchy of contact displacements, while the normal components of the finite middle edge rule out two nearly constant local profiles at once. The latter use is invisible in a model retaining only the leading positions of the contacts.
