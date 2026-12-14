# Three visits to an unknown analytic scatterer
## Separating two moving contacts by the growth of a holomorphic function

*Research draft. Proposed proof, not externally reviewed or formalized.*

> **导读**　两座障碍物已经固定，只测绕过它们的周期轨道，第三座能测多准？容许碰第三座一次、两次时，若周长误差是 $`e^{-H}`$，能保证的形状精度分别是 $`e^{-cH^{1/2}}`$、$`e^{-cH^{3/4}}`$。本文给出第三档：$`e^{-cH^{7/8}}`$，而且只用与精度位数同阶的读数。
>
> 三次碰撞的困难在于一次测量只给出三个接触处的加权和。扣掉已有的中心估计后，仍有两个点，且最后一段改变时，偏偏是离中心较近的点移动得更快。我们不直接猜哪一项更重要。先用较少的读数逼出复圆盘上的最小增长率，再让两项在不同半径上竞争。每个有效的尺度都迫使最大模曲线多弯一次。

### 1. The measurement

We use the setting of [V: One visit or two: the precision of a static billiard measurement](one-visit-or-two-the-precision-of-a-static-billiard-measurement.md). The known disjoint planar bodies $`D_1,D_2`$ have real analytic boundaries of positive curvature. The compact convex third obstacle D, with the same regularity, is contained in a fixed compact subset of the region of points lying on no line meeting both of the first two bodies. Fix one side of the line through their closest points. The support function h of D is holomorphic with a fixed bound on a fixed strip $`|\Im\theta|<a`$, and $`h+h''`$ has a fixed positive lower bound. For lower bounds assume there is a member with strict margins as in [V].

For an admissible cyclic word in the three labels write $`L_D(w)`$ for the perimeter on this table; adjacent labels must differ, including across the join. Repetitions count all their visits. Let $`\mathcal W_3`$ contain all such words with at most three occurrences of 3, and let $`\mathcal U_3`$ consist of concatenations of one, two or three blocks of the form

```math
w_j=3(12)^{j-1}1,\qquad j\ge1.
```

For a list $`\mathcal V`$, put

```math
\mathcal E(\mathcal V;N,H)=
 \inf_{\mathcal J\subset\mathcal V,\ |\mathcal J|\le N}
 \sup\{d_{\rm H}(D,\widetilde D):
      |L_D(w)-L_{\widetilde D}(w)|\le e^{-H}\quad(w\in\mathcal J)\}.
```

The supremum is over admissible pairs. We allow either N or H to be infinite. The errors are absolute, not normalized by period.

**Theorem 1.** With $`T=\min(N,H^{7/8})`$ sufficiently large and finite,

```math
e^{-CT}\le \mathcal E(\mathcal W_3;N,H)
             \le \mathcal E(\mathcal U_3;N,H)\le e^{-cT}.             \tag{1}
```

The constants depend only on the a priori data. The lower estimate, including its bounded-noise adaptive version, is [V, §6]. The upper one uses a fixed list.

The statement concerns stability for one unknown obstacle on the prescribed side, not geometric rigidity of a table with no known pair. We use [V, §§2–5], in particular the cut coordinates and the two-contact calibration. All logs are natural. Positive constants c and C can change from line to line.

### 2. The force across a long gap

We detail the local facts needed for more than two visits. Let d be the distance of the known pair, and $`\mu\in(0,1)`$ the stable multiplier of its closest orbit per two collisions. Write $`\lambda=-\log\mu`$. For two exterior points z and z' in our region define $`V_j(z,z')`$ by the shortest polygon from z through the $`2j-1`$ indicated bodies $`(12)^{j-1}1`$ to z', less $`2(j-1)d`$. In particular $`V_j(z,z)=2f_j(z)`$ with the free arm functions of [V, (4)]. Minimizing over the closed known bodies gives the same rays as in [V]. The function is symmetric and convex. In what follows all endpoint estimates are on a compact convex set in the allowed region containing our obstacles in its interior. This is possible by the convexity in [V, §2].

Use the limit f of $`f_j`$, and write $`B`$ for a real analytic function of one sign, with $`B^2/2`$ the function b of [V, Lemma 3]. In particular, $`\nabla f`$ is a unit vector and

```math
dB\ne0,\qquad dB(\nabla f)=0.                 \tag{2}
```

We will use

```math
V_j(z,z')=f(z)+f(z')-\mu^j B(z)B(z')+O(j\mu^{2j}).           \tag{3}
```

This holds in a uniform complex neighborhood, also with derivatives on smaller neighborhoods. Moreover the initial endpoint derivative can be written **exactly** as

```math
\nabla_z V_j(z,z')=\Psi(z,z',\rho),\qquad
        \rho=\mu^j(1+O(j\mu^j)),                                     \tag{4}
```

where $`\rho`$ depends on both endpoints and j. The same $`\rho`$ gives the other derivative by swapping the endpoints. The analytic function $`\Psi`$ is independent of j and satisfies

```math
\Psi(z,z',0)=\nabla f(z),\qquad
            \Psi_\rho(z,z',0)=-B(z')\nabla B(z).
```

In (4) one does not differentiate the approximation to the length with $`\rho`$ held fixed.

Here is the verification. Use [V, (7)–(9)] at a fixed large odd cut k from each end, with the second ray read backwards. In those coordinates the return is
$`(X,Y)\mapsto(X e^{-\phi(I)},Y e^{\phi(I)})`$, $`I=XY,\ \phi(0)=\lambda`$, and reversal interchanges X and Y. The cut on an initial ray is $`X=\mathcal A(z,Y)`$ with $`\mathcal A(z,0)=a(z)`$. Write primes for the other ray. The matching conditions are

```math
Y=\mu^{-k}\rho X',\quad Y'=\mu^{-k}\rho X,\qquad
         \rho=\mu^k e^{-(j-k)\phi(I)},\quad I=XY=X'Y'.                \tag{5}
```

The two cuts are on the indicated branches and the intervening segment stays in the return box. Indeed the two-ended contraction of [V, proof of Lemma 3] applies with arbitrary endpoints in the compact set: comparing the interior alternating string with the two-cycle puts its middle exponentially close to that cycle; convergence at either fixed cut follows by uniqueness of the infinite ray. Thus the first two equations solve analytically in a free $`\rho`$ near zero. The last one gives (4) for the actual value: first use exponential smallness in the box, then $`I=O(\rho)`$. Equivalently substitute $`\rho=\mu^j r`$ and solve at $`r=1`$ in the two parameters $`\mu^j,(j-k)\mu^j`$ by the analytic implicit function theorem.

For the value, the two initial lengths U and $`U'`$, with their chart primitives subtracted, are stationary in Y and $`Y'`$ at zero, respectively. The reversal correction is $`-I`$ and the return corrections total $`O(jI^2)`$, exactly as in [V, §2]. This gives (3) with $`B=\mu^{-k/2}a`$. For (4) simply use the initial unit direction, pointing back to z, from the first two equations of (5). It is analytic in the free $`\rho`$; comparing its first two terms at the actual values with the derivative of (3) gives the displayed coefficients. These arguments are local with uniform radii by compactness. In particular we do not need an interpolation estimate in the two independent parameters $`\mu^j,j\mu^j`$.

### 3. Geometry of the three points

Write $`Z(\theta)=h(\theta)n(\theta)+h'(\theta)n'(\theta)`$ with $`n(\theta)=(\cos\theta,\sin\theta)`$. The derivatives of Z on a smaller strip are uniformly bounded. Denote by $`\theta_*`$ and $`\theta_m`$ the minimizing normal angles for f and $`f+f_m`$ on D. Choose real representatives in a common short interval. By [V, (13),(18)],

```math
\theta_m=\theta_*+c_D\mu^m+O(m\mu^{2m}),
                         \quad c\le |c_D|\le C.                     \tag{6}
```

At these angles the second derivatives along the boundary of the respective functions are bounded below by a positive constant, by the curvature and gradient bounds.

For a three-visit word assign the gap m to AB, n to AC, and p to BC. Directions of traversal do not matter since these gaps are palindromes. Denote the angles of A and B relative to $`\theta_m`$ by x and y, and that of C relative to $`\theta_*`$ by z. We use the following ranges with M a large positive integer:

```math
R=M^2,\qquad S=M^4,\qquad
       M\le m\le2M,\quad 5R\le n\le6R,\quad R^{4/3}\le p\le 2S.      \tag{7}
```

**Lemma 2.** For fixed D, m and n in these ranges, the three angles $`x,y,z`$ and the positive length-gradient weights $`a_1,a_2,a_3`$ are evaluations of bounded analytic functions of one variable $`\rho`$ on a disk of fixed radius, at values

```math
\rho_p=\mu^p(1+O(p\mu^p)).
```

The weights are bounded away from zero there after reducing the radius. With $`X=x(0),\ Y=y(0)`$,

```math
\begin{split}
       c\mu^n\le |X|\le C\mu^n,\qquad |Y|&\le C\mu^{m+n},
           \qquad |z(0)|\le C\mu^n,\\
                    c\mu^m\le |x'(0)|&\le C\mu^m.                    \tag{8}
 \end{split}
```

The prime here means a derivative in $`\rho`$.

**Proof.** The objective with the three vertices free is, apart from a constant,

```math
V_m(A,B)+V_n(A,C)+V_p(B,C).                         \tag{9}
```

Take the three tangential equations (derivatives with respect to the three angles), replacing the endpoint gradients of the last gap by (4) at a free $`\rho`$. For $`n=\infty,\ \rho=0`$, the solution is $`x=y=z=0`$: on the diagonal each derivative of $`V_m`$ is $`df_m`$, and the last two gaps add the separated f terms. The tangential matrix there is block diagonal between AB and C. Its diagonals are bounded above and below by positive constants, by convergence to three independent objectives $`2f`$. Its sole off-diagonal pair has entry

```math
-\mu^m\big((B\circ Z)'(\theta_m)\big)^2+O(m\mu^{2m}),           \tag{10}
```

with B in the composition denoting the function of (3). The square stays bounded away from zero by (2) and (6).

For finite n at $`\rho=0`$, the solution changes by $`O(\mu^n)`$ by the implicit function theorem. The forcing term in the A equation has leading value
$`-\mu^n(B\circ Z)'(\theta_m) B(Z(\theta_*))`$, bounded away from zero after division by $`\mu^n`$. The B equation has no direct forcing, and C is uncoupled in the old matrix. Thus the diagonal inverse gives $`|X|\asymp\mu^n`$; the B shift is $`O(\mu^{m+n}+\mu^{2n})`$ by the old off-diagonal bound. This proves the first line of (8).

At this new solution the inverse matrix entry AB has modulus comparable to $`\mu^m`$, by (10) and an $`O(\mu^n)`$ perturbation; AC is $`O(\mu^n)`$. Differentiating the free equations in $`\rho`$ gives no A forcing, a B forcing bounded away from zero by (4) and (2), and a bounded C forcing. This proves the second line of (8). Uniform analytic bounds in a fixed disk follow from (3)–(5), compactness and the nonsingular limiting diagonal system. At the actual points all outward normal components of the negative gradients are positive and bounded below, by convergence to $`2f`$ at its minimum. These components are the weights $`a_i`$; use the normal dot products, not complex absolute values, to extend them. Finally the actual minimizers belong to the solution branch, by uniform convergence in (3) and uniqueness and nondegeneracy at the limit. This proves the lemma. $`\square`$

### 4. Baseline measurements and their local precision

Take a second obstacle with support function $`\widetilde h`$ and put $`u=\widetilde h-h`$. Use all the triple marks from (7). We also use double marks $`w_i w_j`$ with

```math
i\in [M,2M]\cup [R,2R],\qquad
    j\in [S,2S]\cup\{3S,3S+1\}.                                     \tag{11}
```

All indices are integers. Suppose every indicated discrepancy is at most $`e^{-C_0 S^2}`$ for a sufficiently large fixed $`C_0`$. We claim that

```math
\begin{split}
    \sup_{|\zeta|\le\mu^{3S}}|u(\theta_m+\zeta)|&\le e^{-c_0 S^2}
                     &&(M\le m\le2M),\\
    \sup_{|\zeta|\le\mu^{3R}}|u(\theta_*+\zeta)|&\le e^{-c_0 S^2}.
 \end{split}                                                        \tag{12}
```

These are complex disks centered on the **first** table. In particular, they say more locally than a uniform error on the real circle.

We spell out the estimates from [V, §§4–5]. For fixed i, the two added columns calibrate the minimizing angles for $`f+f_i`$ on the two tables to within
$`C(S\mu^{3S}+e^{-C_0 S^2}\mu^{-3S})=o(\mu^{2S})`$.
Indeed the constant and $`\mu^j`$ coefficients in the minimum are the two injective readings of [V, (11),(13)], with the uniform inverse bound there. For a column j in $`[S,2S]`$, both actual angles lie on the same side of $`\theta_i`$, at distances between $`c\mu^j`$ and $`C\mu^j`$, by [V, (13),(16)]. By convexity the two minimum values differ by an amount between the negative gradient magnitudes times u at their respective angles, with the same negative sign at both ends, as in [V, (15)]. Thus there is an intermediate angle at which $`|u|\le C e^{-C_0 S^2}`$. Keep columns spaced by a sufficiently large fixed integer. Two nodes in one row have separation at least $`c\mu^{\min(j,j')}`$.

We use the elementary disk interpolation bound. For q nodes within distance r of the center of a fixed disk of holomorphy, with

```math
P=\max_i\sum_{j\ne i}\log^+(1/|\xi_i-\xi_j|),
```

the supremum at distance at most r from the center is bounded by

```math
E e^{P+Cq}+C(Cr)^q,                                  \tag{13}
```

provided the function has a fixed bound on the disk, its moduli at the nodes are at most E and r is sufficiently small. This is Lagrange interpolation and the Cauchy integral for its remainder. For $`i=m`$, take $`r=C\mu^S,\ q\asymp S,\ P=O(S^2)`$, proving the first line of (12). For $`i\in[R,2R]`$, retain an arithmetic progression at a sufficiently large fixed spacing as well. By (6) nodes in distinct rows are separated by at least $`c\mu^{\min(i,i')}`$. Thus $`P=O(S^2+R^2 S)=O(S^2)`$, there are $`\asymp RS`$ nodes, and $`r=C\mu^R`$ suffices about $`\theta_*`$. The second line follows since $`R^2 S=S^2`$.

A second use of convexity, this time **without** an intermediate node, handles the three moving contacts. Denote their angles on D by $`\theta_i^o,\ 1\le i\le3`$. In the notation of Lemma 2 they are $`\theta_m+x,\theta_m+y,\theta_*+z`$. For each triple in (7),

```math
\left|\sum_i a_i(\rho_p)u(\theta_i^o)\right|
       \le e^{-C_0 S^2}+ C\sum_i
          \left(|u(\theta_i^o)|^2+|u'(\theta_i^o)|^2\right).          \tag{14}
```

Indeed the objective (9) is a convex function of the three **planar** points. At its minimum its gradients are $`-a_i n(\theta_i^o)`$. Minimizing the tangent plane on the second triple of bodies bounds the length difference below by minus the displayed sum before absolute values. For an upper bound use as competitors the three points on $`\widetilde D`$ with exactly those old normals. Their displacements are $`u n+u'n'`$ and (3) bounds the Hessian, giving the quadratic errors. In particular the bound does not lose an uncontrolled error on the scale of the displacement of the new normals.

### 5. An unknown local size

Fix m in its range. Write $`v(z)=u(\theta_m+z)`$, and

```math
M_v(r)=\max_{|z|\le r}|v(z)|,\qquad
  h_0(s)=\log M_v(e^s),\qquad A=-h_0(-12\lambda R).                 \tag{15}
```

We may exclude $`u\equiv0`$. The three-circles inequality says that $`h_0`$ is convex, and a fixed outer radius has bounded log maximum from above. From the first line of (12) applied at log radius $`-3\lambda S`$, we get

```math
A\ge c R S.
```

The aim is $`A\ge c' S^2`$. Assume henceforth $`A\le c_0 S^2/4`$, as otherwise this holds already. On

```math
-11\lambda R\le s\le-3\lambda R
```

one has, for all one-sided slopes,

```math
-A\le h_0(s)\le-c A,\qquad c S\le h_0'(s)\le C A/R.           \tag{16}
```

The first inequalities use monotonicity and the chord to the outer radius; the lower slope bound uses the chord from $`-3\lambda S`$, the upper one the chord to the outer radius. This is where a rather small number of double marks provides substantial extra information.

Set $`r=|X|`$, $`s_n=\log r=-\lambda n+O(1)`$, as in (8). Take an integer

```math
P=\lfloor\delta\sqrt A\rfloor
```

with $`\delta>0`$ fixed sufficiently small. Then $`[P,2P]`$ lies inside the p range of (7), since $`\sqrt{RS}=R^{3/2}`$; in particular $`P/R\to\infty`$. The scale is selected for a **proof** about this pair of obstacles, not to choose the measurements, which were fixed beforehand.

Consider the analytic function

```math
W(\rho)=a_1(\rho)v(x(\rho))+a_2(\rho)v(y(\rho)).
```

For $`p\in[P,2P]`$ we have

```math
|W(\rho_p)|\le M_v(r)e^{-c A}.                  \tag{17}
```

To see this, $`\rho_p=O(\mu^P)`$, so $`x(\rho_p)`$ is within $`o(r^2)`$ of X, $`|y(\rho_p)|=o(r)`$, and $`|z(\rho_p)|=O(\mu^n)`$. By the upper slope bound in (16),
$`M_v(r+2r^2)\le2M_v(r)`$.
Cauchy's estimate with radius $`r^2`$ bounds the first derivatives at the first two points of (14) by $`C r^{-2}M_v(r)`$. At the third point the second line of (12) bounds value and derivative by $`e^{-c_0 S^2+O(R)}`$. Now $`e^{-A}\le M_v(r)\le e^{-c A}`$ and $`A\gg R`$ with $`A/R\to\infty`$; (14) proves (17).

### 6. Suppressing the second point

On the complex disk $`|\rho|\le r\mu^{m/2}`$, (8) and the fixed-radius analytic bounds give

```math
|x(\rho)-X|\le C r\mu^{3m/2},\qquad
    |y(\rho)|\le C r\mu^{m/2}.
```

Hence $`|W|\le C M_v(r)`$ by (16), since the upper slope is polynomial in M. On the same disk the second term alone has modulus at most

```math
C M_v(r)e^{-c mS}                     \tag{18}
```

by the lower slope in (16). The advantage is proportional to m, although the fast motion is at this second point.

Interpolate W at all the $`\rho_p,\ P\le p\le2P`$, and evaluate in the smaller disk $`|\rho|\le r\mu^{2m}`$. For $`p<p'`$ the nodes have separation at least $`c\mu^p`$, so the interpolant is at most $`M_v(r)\exp(-c A+C P^2)`$, by (17). With $`\delta`$ sufficiently small this is $`M_v(r)e^{-c'A}`$. The Cauchy remainder on the circle of radius $`r\mu^{m/2}`$ is at most

```math
C M_v(r)(C\mu^{3m/2})^{P+1}.
```

Indeed the nodes are $`o(r\mu^{2m})`$ and the ratio bound follows factor by factor in the Cauchy product. Since $`P\le S`$ and $`A/(mP)\to\infty`$, subtracting (18) and using the lower bound on $`a_1`$ gives

```math
|v(x(\rho))|\le M_v(r)e^{-c mP}\quad (|\rho|\le r\mu^{2m}).
```

The image contains the disk of radius $`c r\mu^{3m}`$ about X. In fact its linear term has modulus at least $`c\mu^m|\rho|`$ and the remainder is $`O(|\rho|^2)`$, so the disk inclusion follows on the boundary by Rouché's theorem. Thus

```math
\max_{|z-X|\le c r\mu^{3m}} |v(z)|
                                      \le M_v(r)e^{-c mP}.         \tag{19}
```

This conclusion is relative to the actual circular maximum, not to a fixed a priori bound.

### 7. Curvature of the maximum and conclusion

We show that (19) forces

```math
J_n=h_0(s_n-1)+h_0(s_n+1)-2h_0(s_n)\ge c P.            \tag{20}
```

Choose an integer l within one of a supporting slope at $`s_n`$; by (16) it is bounded by a fixed polynomial in M. Normalize on the annulus $`e^{-1}\le|w|\le e`$ by

```math
V(w)=\frac{v(Xw)}{M_v(r) w^l}.
```

By convexity, on the annulus $`\log|V|\le J_n+1`$. Indeed at either boundary circle subtracting the supporting line costs at most the sum of the two nonnegative deviations from that line, namely $`J_n`$, before rounding. On the unit circle the maximum is exactly one. On $`|w-1|\le c\mu^{3m}`$ we have $`\log|V|\le-c' mP`$ by (19), since $`l\mu^{3m}\to0`$.

Apply three circles centered at 1, with the last tiny disk, the disk of radius $`1/16`$, and that of radius $`1/4`$. The tiny disk has weight at least $`c/m`$ in the upper bound for the middle log maximum. Consequently that maximum is at most $`J_n+1-cP`$. Propagate the bound on disks of radius $`1/16`$ around the unit circle: take steps of length at most $`1/32`$, and apply three circles at the new center with radii $`1/32,1/16,1/4`$. All the disks stay in the annulus. Only a fixed number of steps is required, so the log maximum on the unit circle is at most $`J_n+1-c'P`$. This proves (20).

By (8), retaining n at a sufficiently large fixed spacing gives $`\asymp R`$ disjoint intervals $`[s_n-1,s_n+1]`$ inside (16). Each $`J_n`$ is at most the increase of the slope across its interval. Thus

```math
C A/R\ \ge\ c R P\ \ge\ c' R\sqrt A .
```

This forces $`A\ge c R^4=c S^2`$, as desired. We have proved

```math
\max_{|\zeta|\le\mu^{12R}}|u(\theta_m+\zeta)|
                     \le e^{-c_1 S^2}\qquad(M\le m\le 2M).           \tag{21}
```

Choosing P from the unknown A was essential to this argument: a fixed p window of size S could charge more for interpolation than the available precision of the linearization.

Finally keep m at a sufficiently large fixed spacing. The centers in (21) have separations at least $`c\mu^{\min(m,m')}`$ by (6). In the real interval of radius $`\mu^{12R}`$ about each center take $`K=\lfloor\gamma R^3\rfloor`$ equally spaced nodes, with a fixed small $`\gamma>0`$. These are for interpolation only, not extra data. The number of nodes is $`q\asymp M K`$. The log denominator cost per node is at most

```math
C K(R+\log K)+C M^2 K\le C'\gamma S^2,
```

by separating its own cluster and the others. Take $`\gamma`$ small relative to $`c_1`$. By (21) and the interpolation estimate [V, (17)] (Lagrange interpolation in a fixed disk followed by finitely many three-circle steps), we get

```math
\|u\|_{\infty,\mathbb R}
                                      \le e^{-c M^7}.
```

The left side is the Hausdorff distance. The number of marks in (7), (11) is at most $`C M R S=C M^7`$, with absolute length error allowance $`e^{-C_0 M^8}`$. For the upper bound in (1) take M a sufficiently small constant times $`T^{1/7}`$, rounded down. The assumed precision and count then suffice. $`\square`$
