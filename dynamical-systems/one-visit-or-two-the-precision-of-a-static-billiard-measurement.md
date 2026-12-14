# One visit or two: the precision of a static billiard measurement
## Arbitrarily sparse uniqueness and two sharp exponents for an unknown obstacle

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim.*

> **导读**　两座障碍物的位置和形状已知，第三座只知道在哪一侧。这里不用移动任何东西。取一组特殊周期轨道，每条只碰第三座一次或两次。就算只留下任意稀疏的无穷多个周长，也仍能唯一确定第三座。
>
> 噪声下却有区别。若周长只能读到小数点后 H 位，只碰一次大约能保证形状的根号 H 位。多碰一次，把这个数提高到了 H 的四分之三次方。这里的指数上下相合，哪怕反例要同时骗过所有至多两访的标记，也不只是假设所用的那一小批标记。
>
> 原因是反射点组成一排指数聚集的点。允许第二次访问，第一排的每一点又长出第二排。证明中不能把这些点当成已知的取样位置，因为它们也随待测的边界移动。我们先用两个长周期标定每一排的聚点，再用凸性把读数差搬到两座候选障碍物之间的某个法向上。

### 1. Data and results

Fix disjoint compact planar convex bodies $`D_1,D_2`$ with nonempty interiors and regular real analytic boundaries of positive curvature. The unknown third obstacle D has the same regularity. No line meets all three. Write $`L(w)`$ for the exterior billiard perimeter for the cyclic word w on $`1,2,3`$, where 3 denotes D, no adjacent letters agree (also at the ends) and repetitions count their whole length. Define

```math
   w_j=3(12)^{j-1}1,\quad l_j=L(w_j),\qquad
                      l_{m,n}=L(w_m w_n),\qquad l_{j,j}=2l_j .        \tag{1}
```

These are the marks in [Osterman, author version, pp. 3–4](https://arxiv.org/pdf/2208.12244). His Theorem B uses the collection of double marks and a known pair of obstacles. We make the following placement convention explicit. In comparing two D's the labelled pair is fixed in the same coordinates, and the D's are on the **same side** of the line through the closest points of the pair. Thus we may place that line vertically, with both candidates to the right. Our conclusions concern recovery in those coordinates, not the problem when the two reference obstacles are also unknown.

**Theorem 1.** Any infinite subset of the pairs $`(m,n)`$ in (1) determines D. This includes the use of just one fixed column with an arbitrary infinite choice of rows, or just the diagonal at arbitrary unbounded indices. Equality may be relaxed to an error smaller than $`e^{-B\max(m,n)}`$ for every fixed $`B>0`$ eventually on the subset. The same uniqueness holds for real analytic first variations of the support function from the corresponding first variations of lengths. Without the side information the argument gives at most two candidates, at most one on each side.

There is a finite-order version of uniqueness. Write $`0<\mu<1`$ for the contracting multiplier per **two** collisions of the closest orbit of $`D_1,D_2`$. For any two different candidates on the same side, the signed difference of their double perimeters satisfies

```math
  l'_{m,n}-l_{m,n}\sim
   \begin{cases}
      c(\mu^m+\mu^n)^r,& \min(m,n)\to\infty,\\
      c_b\mu^{r_b n},&m=b\ \text{fixed},\ n\to\infty ,
   \end{cases}                                                       \tag{2}
```

for nonzero constants and nonnegative **integer** powers. Here the prime denotes the second candidate. Once the constant and linear discrepancies vanish the power is the order of contact, meaning the degree of the first differing Taylor coefficient of two tangent boundary graphs. The two alternatives in (2) need not use the same contact point.

Here and below absolute length errors are used, not errors per collision. For $`s=1,2`$, let $`\mathcal W_s`$ consist of **all** cyclic words with at most s occurrences of 3. Let $`\mathcal U_s`$ be the smaller lists consisting of the $`l_j`$ if $`s=1`$, the $`l_{m,n}`$ if $`s=2`$. Choose a fixed compact subset of the open region on the prescribed side in which no point lies on a line meeting both reference bodies. The unknown D must lie in this compact subset. Its support function is holomorphic and bounded by a fixed constant on a fixed strip $`|\Im\theta|<a`$, $`a>0`$; its radius of curvature is bounded below by a fixed positive constant. Call this class $`\mathcal K`$. For lower bounds suppose some admissible D satisfies the bounds with strict margins, including the placement in the compact subset. A small disk with suitable fixed bounds suffices.

For a list $`\mathcal V`$, a number N of measurements, and a precision H, define

```math
 \mathcal E(\mathcal V;N,H)=
    \inf_{\substack{\mathcal J\subset\mathcal V\\|\mathcal J|\le N}}
    \sup\big\{d_{\rm H}(D,D'):D,D'\in\mathcal K,\
        |L_D(w)-L_{D'}(w)|\le e^{-H}\ \text{for all }w\in\mathcal J\big\}.
```

Here $`d_{\rm H}`$ is Hausdorff distance. We allow $`N=\infty`$ (the whole list), or $`H=\infty`$ (exact readings). This diameter formulation is equivalent up to constants to worst error with bounded deterministic noise of half the indicated tolerance: choose any compatible object, or give two compatible objects the same midpoint readings.

**Theorem 2.** For $`s=1,2`$, let

```math
             T_s=\min\{N,H^{1-2^{-s}}\}.
```

For all sufficiently large finite $`T_s`$,

```math
  e^{-C T_s}\ \le\ \mathcal E(\mathcal W_s;N,H)
       \ \le\ \mathcal E(\mathcal U_s;N,H)\ \le\ e^{-c T_s}.           \tag{3}
```

The constants may depend on the reference pair and class. The lower bounds also apply to deterministic adaptive measurements in the bounded-noise formulation. For single visits a fixed column of double marks works in place of the diagonal for the **upper** rate. The two-visit upper bound uses a rectangular array with side lengths of orders $`T_2^{1/3},T_2^{2/3}`$. Repeating a word charges every visit; arbitrarily many repetitions at the cost of the primitive word are not allowed.

The lower bound for $`\mathcal W_s`$ with the same formula for $`T_s`$ holds for every fixed $`s\ge1`$. We do not prove matching upper rates beyond two visits.

The only normal form input used below is [A, *Analytic conjugacy near the whole trapped set of an open billiard*](analytic-conjugacy-near-the-whole-trapped-set-of-an-open-billiard.md), §§2–3, restricted to a two-cycle. We use no inverse theorem. For the leading exponential in the one-visit perimeter see also the [Bálint–De Simoi–Kaloshin–Leguil erratum, Theorem A](https://leguil.perso.math.cnrs.fr/Articles/BDKL-erratum.pdf): the coefficient does not split according to parity. We need the leading term with a variable external point, including its derivatives and the transversality of the associated two real readings.

### 2. An alternating arm to a free endpoint

Let $`\mathcal O`$ be the above open region on the chosen side. It is convex: for a point z in it,
$`\det(P_2-P_1,z-P_1)`$ has one fixed strict sign for all $`P_i\in D_i`$, by connectedness; conversely those inequalities characterize the region. We can put all possible D's in the interior of one compact convex subset of $`\mathcal O`$, enlarging the convex hull slightly. In Theorem 1 it is enough to do this for the two D's under consideration. All uniform statements about z can use a slightly larger such compact set.

Let d be the distance of the pair and put

```math
 f_j(z)=\min \big\{|z-P_1|+\textstyle\sum_{i=1}^{j-1}|P_i-P_{i+1}|\big\}
                          -(j-1)d,\qquad z\in\mathcal O,               \tag{4}
```

with $`P_i`$ in body 1 for i odd, body 2 for i even. Subtracting the constants gives bounded functions on compact sets: the sequence is nondecreasing, and comparison with the closest orbit gives an upper bound. They are convex by joint convexity. Each finite minimizer is unique and analytic in z. Indeed the length gradient at any vertex cannot vanish at a minimizer: a through leg is excluded by separation and convexity, and at the first vertex also by the choice of $`\mathcal O`$. The minimizer is therefore on the boundary at each position, with the ordinary specular law, normal at the final point. Uniqueness follows by strict convexity of the bodies and convexity of the objective, since the midpoint of two differing solutions would be interior at a differing vertex. The boundary Hessian is positive definite: in addition to the nonnegative Euclidean length Hessian it has a diagonal contribution of curvature times the norm of the gradient at each position. This proves analyticity by the implicit function theorem. In particular $`\nabla f_j`$ is the unit vector from the first vertex to z.

The same minimization principle holds for the cyclic words, by the same argument or [A, §2]. The two visits to 3 in (1) have the same position by reversal symmetry. More explicitly, the string of alternating letters from one 3 to the other is reversed into itself, exchanging the visits. The two halves of this string about its midpoint are traversals of the same free arm in opposite directions. Thus

```math
 \frac{l_{m,n}}2-(m+n-2)d=\min_{z\in D}(f_m+f_n)(z),\qquad
             \frac{l_j}2-(j-1)d=\min_{z\in D} f_j(z).                 \tag{5}
```

Conversely any choice of z and two arms gives a competitor, so these identities require no assumption about independent minimization near a putative periodic point.

**Lemma 3.** There are real analytic functions f and b on a neighborhood of our compact z-set such that

```math
               f_j=f-b\mu^j+O(j\mu^{2j}),\qquad b>0.                 \tag{6}
```

The estimate holds with any fixed number of derivatives on that set. The vector $`e=\nabla f`$ is a unit vector, from the first vertex of the infinite alternating arm toward z; $`db\ne0`$ and $`db(e)=0`$. Moreover $`b(z)=b(z')`$ implies the same oriented initial line and the same first vertex for the two arms; z and $`z'`$ differ by a displacement along e.

**Proof.** The minimizers in (4) converge on every fixed initial string, locally uniformly, to the infinite arm. Here are details of the compactness assertion. Take a subsequential limit, also allowing z to converge. The resulting infinite path satisfies the reflection law with uniformly positive normal cosines. The latter follows from compactness and exclusion of a through leg at each of the finitely many triple types. Two such infinite paths with the same z agree: on a common finite string, the sum of squared distances of corresponding interior vertices is bounded by C times the sum for the two endpoints, by [A, (3)]. This uses gradient monotonicity for the convex length function and positive curvature at the interior vertices only, so also holds when the initial endpoint is z. Peeling off the endpoints contracts the squared sum by a fixed factor. In the uniqueness argument keep the common initial endpoint and peel only from the far end, starting with at most linear growth. Applying the two-ended bound against the closest alternating orbit on intervals far from the initial z also gives uniform exponential convergence along the infinite arm to the two-cycle. Compactness and uniqueness prove the assertion including continuity in z.

Use counterclockwise arclength s and tangential velocity r; let $`J(s,r)=(s,-r)`$ be reversal. On body 1 near the closest point write the two-step return in real analytic symplectic coordinates as

```math
       N(X,Y)=(X e^{-\phi(I)},Y e^{\phi(I)}),\qquad
         I=XY,\quad e^{-\phi(0)}=\mu,\qquad J(X,Y)=(Y,X).              \tag{7}
```

Indeed [A, Lemma 3] gives the return form. For clarity on the extra normalization, in those coordinates the product of reversal with the swap is symplectic and commutes with N. Such a germ is $`(X c(I),Y/c(I))`$, as follows by comparing the first nonresonant terms and then using the Jacobian, as in [A, Lemma 4]. Its constant $`c(0)>0`$ since the stable and unstable frame vectors have positive position components and J preserves position. A diagonal change with factor $`\sqrt{c(I)}`$ thus gives (7), taking the product in the order J after the swap.

Cut at a fixed sufficiently late **odd** visit index k. As the starting direction from z varies through angle $`\alpha`$ near the infinite ray, let $`q=(X,Y)`$ be the collision state at k. The infinite arm is on $`Y=0`$, since its future stays in the return box. At this ray $`Y_\alpha\ne0`$. In fact the variation at the first hit has components $`ds,dr`$ of the same strict sign: the source is fixed and $`dr/ds`$ is the second derivative of the distance to z along the boundary, strictly positive at an illuminated point. Also $`ds/d\alpha\ne0`$ by transversality. Subsequent steps preserve that same-sign cone up to overall sign by the positive matrix for $`-DF`$ in [A, §2]. In the cut box the tangent to the stable axis has opposite-sign components. We have therefore an analytic ray and a coordinate $`X=a(z)`$ by implicit solution. The value a is nonzero since the exact closest orbit at the cut would trace back to a line through both reference bodies and z. Hence a has one sign on our connected z-set.

For an arm of length j the normal endpoint condition gives at this cut

```math
                N^{j-k}(X,Y)=J(X,Y),\qquad
                Y=X\mu^{j-k}e^{-(j-k)(\phi(XY)-\phi(0))}.            \tag{8}
```

To check use of the local return throughout, reverse the arm about its normal endpoint. Between the two cuts the alternating orbit lies uniformly close to the closest orbit by the two-ended contraction on the full doubled arm, for k large enough. This includes the reflected middle even when that middle is on body 2. The initial portion converges as just proved. Write $`q_j=\mu^{j-k}`$, $`Y=q_j Z`$, using Y as the direction parameter by transversality. The equation for Z has an analytic solution near $`Z=a`$ in $`q_j,(j-k)q_j,z`$ with derivative of left minus right in Z equal to one at zero. The actual branch is this one: (8) first gives exponential smallness since the multiplier on the box is strictly less than one in modulus, and then $`Y/q_j\to a`$. In particular

```math
          Y=a q_j+O(j q_j^2),\qquad X=a+O(q_j)
```

with derivatives by the same implicit solution.

To track length, let $`B`$ be the primitive correction in the chart, so $`r\,ds=Y\,dX+dB`$ and $`B(Jq)+B(q)=-XY`$ after setting the constant. The latter follows by pulling back the primitive by reversal. Let U be the actual length from z to the cut for nearby initial rays. At fixed z, $`dU=r\,ds`$ at the cut, by telescoping the first variation. By [A, (11)] or integrating $`-I\,d\phi`$ for a return, the full doubled length is

```math
 2U+B(Jq)-B(q)+(j-k)\left(2d-I\phi(I)+\int_0^I\phi(w)\,dw\right).
```

The first three terms are $`2(U-B)-XY`$; the derivative of $`U-B`$ in Y at $`Y=0`$ is zero. The correction inside the parentheses to $`2d`$ is $`O(I^2)`$. Subtracting $`2(j-1)d`$ and dividing by two proves (6) with

```math
                  b(z)=\tfrac12\mu^{-k}a(z)^2 .                       \tag{9}
```

All expansions are analytic in the local variables used above, giving the uniform derivative estimates by a finite cover.

For the remaining assertions, the cut point $`(a,0)`$ determines the backwards ray to the first vertex, including that vertex and the line back to z. Indeed the k minus one prescribed reflections backwards are unique, and give analytic functions $`P(a),e(a)`$ near each actual a. Thus
$`z=P(a(z))+t(z)e(a(z))`$ with $`t(z)>0`$. Differentiation forces $`da\ne0`$ and $`\ker da=\mathbb R e`$. The sign choice for a and (9) imply all assertions, since $`\nabla f_j\to\nabla f`$. This proves Lemma 3. $`\square`$

### 3. Two readings at a limiting contact

Use the collection of convex functions

```math
                 G=f,\quad 2f,\quad f+f_b\quad (b=1,2,\ldots).
```

Here b when used as a subscript is an index, not the function in (9). They form a compact set in each fixed differentiability norm on the z-set (including $`2f`$ as a limit). All their gradients are uniformly nonzero; indeed the unit vectors from any two points of $`D_1`$ to an exterior z are never opposite. It follows that

```math
           \nabla G\cdot e\ge c>0,\qquad
               |db(T)|\ge c>0\quad(T\perp\nabla G,\ |T|=1),           \tag{10}
```

using Lemma 3 and compactness. In particular the map $`z\mapsto(G(z),b(z))`$ is a local diffeomorphism. It is also one-to-one. At two equal b values the points lie on one oriented ray from the same first vertex with the same infinite continuation. On the joining segment the continuation is unchanged: one just shortens the longer initial leg, with the same first-order minimum conditions, or uses the same unique infinite reflected path. Thus G increases strictly along that segment by (10). There is a uniform constant such that

```math
                |z-z'|\le C\big(|G(z)-G(z')|+|b(z)-b(z')|\big)        \tag{11}
```

by the local derivative bound, uniform second derivative control and compactness off a neighborhood of the diagonal.

Let $`z_G`$ be the unique minimizer of G on D. Uniqueness follows from convexity, nonvanishing gradient and strict convexity of D. Its outer normal has angle $`\theta_G=\arg(-\nabla G(z_G))`$. Consider perturbed objectives obtained in (5), after constant removal, of the form

```math
             G_\delta(z)=G(z)-\delta b(z)
                       +O_{C^2}(\delta^2\log(1/\delta)).              \tag{12}
```

For a single arm, $`(G,\delta)=(f,\mu^j)`$. For two arms with both indices tending to infinity use $`(2f,\mu^m+\mu^n)`$, and for one fixed arm of index b use $`(f+f_b,\mu^n)`$. The latter estimate is uniform in b and we can use it even with b varying. The error in the two-long-arm case follows by bounding the two individual remainders by the displayed order.

Write $`g=|\nabla G(z_G)|`$, let T be the positively oriented unit tangent of D there, let $`\kappa_D`$ be the curvature there, and set $`Q=G_{TT}+g\kappa_D>0`$, using the ambient Hessian. The minimizing value and normal angle for (12) have the expansions

```math
 \begin{split}
  \min_D G_\delta &=G(z_G)-\delta b(z_G)+O(\delta^2\log(1/\delta)),\\
  \theta_\delta&=\theta_G+\eta(D,G)\delta+O(\delta^2\log(1/\delta)),\\
        \eta(D,G)&=\frac{\kappa_D\, db(T)}{Q},\qquad
                            c\le|\eta(D,G)|\le C .                   \tag{13}
 \end{split}
```

Indeed the derivative in arclength at the old point is $`-\delta db(T)+O(\delta^2\log(1/\delta))`$ and the limiting second derivative is Q. The boundary minimum so obtained is the global one by convexity and the sign of the normal component. All estimates are uniform: the strip bounds give the derivative bounds of every fixed order on the boundary by the parametrization
$`h(\theta)n(\theta)+h'(\theta)n'(\theta)`$, with $`n(\theta)=(\cos\theta,\sin\theta)`$ and $`h`$ the support function; its speed $`h+h''`$ has a positive lower bound. Equivalently the class is precompact in all finite smooth norms with the relevant strict geometric inequalities uniform on its closure. Importantly, the **sign** of $`\eta`$ depends on the point and G, not on the curvature.

To prove (2), use (13) on the two candidates. Unless the constant or linear terms distinguish them, (11) gives a common limiting point with the same normal. Use Cartesian coordinates at this point in the tangent T and inward normal directions. Write the two boundary graphs $`y=h_0(t), h_1(t)`$ with the bodies locally above them. If the bodies are unequal, analyticity gives
$`h_1-h_0=A t^r+O(t^{r+1})`$, $`A\ne0`$, $`r\ge2`$, since equality of germs implies equality by analytic continuation, for instance of support functions. Interpolate by $`h_u=h_0+u(h_1-h_0)`$. On a common small interval the minima along these graphs are nondegenerate and interior for all $`0\le u\le1`$. Their positions are

```math
       t_u=\frac{\delta db(T)}{G_{TT}+g h_u''(0)}
                             +O(\delta^2\log(1/\delta)).
```

No global interpolated obstacle is needed. Differentiate the minimizing values with respect to u. The displacement of the minimizer contributes zero, leaving the inward derivative of (12) times $`(h_1-h_0)(t_u)`$. Thus the second minimum minus the first, divided by $`\delta^r`$, tends to

```math
             g A\, db(T)^r \int_0^1(G_{TT}+g h_u''(0))^{-r}\,du\ne0. \tag{14}
```

Taking account of (5) proves (2), including odd r and different curvatures.

Any infinite subset has, up to exchange of indices, either a subsequence with one fixed index or one with both tending to infinity. Thus (2) proves the uniqueness and precision claims of Theorem 1. For a support variation $`h+\epsilon u+o(\epsilon)`$ differentiable in $`C^2`$, the first variation of a minimum in (5) is $`-|\nabla G_\delta|u(\theta_\delta)`$ at its minimizing point. This follows by differentiating at a nondegenerate minimum; the tangential part of the boundary motion drops out. Equations (10) and (13) show that a nonzero analytic u gives a nonzero leading term of finite integer order in $`\delta`$ on the same subsequences. This proves the first-variation assertion.

### 4. How to use unknown measurement locations

State two elementary observations. At any measurement of (5), let W be its objective, $`\theta,\widetilde\theta`$ the two minimizing normal angles on D and $`\widetilde D`$. Write $`h,\widetilde h`$ for their support functions and $`u=\widetilde h-h`$. Convexity of W gives

```math
  -|\nabla W(z)|\,u(\theta)
    \ \le\ \min_{\widetilde D}W-\min_D W
    \ \le\ -|\nabla W(\widetilde z)|\,u(\widetilde\theta),             \tag{15}
```

where $`z,\widetilde z`$ are the minimizers. For example, use the tangent plane at z and minimize its linear part on $`\widetilde D`$. The gradients are bounded away from zero uniformly. If the perimeter discrepancy is at most $`\epsilon`$, **on every connecting arc** between the two angles there exists some $`\xi`$ with $`|u(\xi)|\le C\epsilon`$, by (15) and continuity.

The second observation is a way to align the centers of a row of readings. For fixed G use the first line of (13) for measurements with parameters $`\delta=\mu^j,\mu^{j+1}`$. If both discrepancies are at most $`\epsilon`$, subtraction gives

```math
          |z_G-\widetilde z_G|+
               {\rm dist}_{\mathbb S^1}(\theta_G,\widetilde\theta_G)
                        \le C\big(j\mu^j+\epsilon\mu^{-j}\big),       \tag{16}
```

using (11) and the angle formula. No estimate on the rate of recovery of the curvature has been used. The uniform gap from zero of $`db(T)`$ implies that once the centers are close the two coefficients $`\eta`$ have the same sign. Their magnitudes lie in the fixed interval in (13).

Here is the analytic estimate we use. Let u have uniformly bounded holomorphic norm on the strip, and let q real points lie in an interval of length at most a sufficiently small fixed $`r_0`$. Suppose $`|u|\le E`$ at these points and

```math
       \max_i \sum_{j\ne i}\log^+\frac1{|\xi_i-\xi_j|}\le P .
```

There are constants depending only on the a priori bounds such that

```math
                 \|u\|_{\infty,\mathbb R}
                 \le C\big(e^{-c q}+E e^{P+C q}\big)^{c'}             \tag{17}
```

for periodic u. To verify this, enclose the cluster in a disk of fixed radius less than the strip width, taking $`r_0`$ less than one tenth that radius. Use polynomial interpolation on the nodes on the concentric quarter disk. Each fundamental polynomial there is at most $`\exp(P+Cq)`$ and the Cauchy integral remainder is exponentially small in q, by comparing the products of distances to the nodes on the two circles. The bound propagates across one real period in finitely many overlapping disks: at a new center inside the small disk take an inner disk contained in it, a larger disk of the original fixed radius on which the a priori bound holds, and use the three-circles inequality to recover the quarter radius. Each step costs only a fixed power.

### 5. Two arrays of readings

Take $`\epsilon=e^{-H}`$, with zero allowed. Constants in the construction are uniform. In the one-visit case take an integer $`R`$ a sufficiently small fixed multiple of $`T_1`$, rounded down. Use the two readings of (16) with $`j=3R`$, and readings $`l_i`$ for indices i in $`[R,2R]`$ separated by a sufficiently large fixed integer J (take an arithmetic progression). There are $`\asymp R`$ such indices. Take R large and $`H\ge C_0 R^2`$, with $`C_0`$ large. The right side of (16) is $`o(\mu^{2R})`$. By (13) both normal angles at i are on the same side of $`\theta_f`$ at distance between $`c_1\mu^i`$ and $`C_1\mu^i`$, using the center of the first body of the comparison, i.e. the center for D, as origin. Hence the intermediate node in (15) may be taken in that range too, using the short arc. Choose J so that $`C_1\mu^J<c_1/2`$. The nodes at $`i<i'`$ are separated by at least $`c_1\mu^i/2`$, giving $`P=O(R^2)`$ in (17). The angles lie in an arbitrarily small arc as R grows. With $`C_0`$ large, (17) gives $`\|u\|_\infty\le C e^{-cR}`$. For convex bodies $`\|u\|_\infty=d_{\rm H}(D,\widetilde D)`$ by the description by supporting half-planes. The number of measurements is within N by taking the initial multiple small enough. The same proof works on any fixed column with $`G=f+f_b`$.

For two visits take an integer M a sufficiently small fixed multiple of $`T_2^{1/3}`$, rounded down, and put $`R=M^2`$. Take row indices m in $`[M,2M]`$ and column indices n in $`[R,2R]`$, both at spacing J; add columns $`3R,3R+1`$. Use every indicated $`l_{m,n}`$. Now $`H\ge C_0 M^4`$ and the number of readings is $`O(M^3)\le N`$ by the initial choice. For each fixed m use $`G_m=f+f_m`$, and (16) at the two added columns. Again the alignment error in each row is $`o(\mu^{2R})`$. Within a row the same argument as for single visits produces nodes separated by at least $`c_2\mu^{\min(n,n')}`$, all within $`C_2\mu^R`$ of the center $`\theta_{G_m}`$ for D.

Crucially the row centers themselves satisfy

```math
       \theta_{G_m}=\theta_{2f}+\eta(D,2f)\mu^m+O(m\mu^{2m})          \tag{18}
```

by (6) and (13), since $`G_m=2f-b\mu^m+O(m\mu^{2m})`$. Increasing J if necessary, the separation across distinct rows is at least $`c_3\mu^{\min(m,m')}`$. Again all nodes are in a small arc. Each of the $`q\asymp MR`$ nodes pays for $`O(R)`$ neighbors in its own row at logarithmic cost $`O(R)`$ each, and $`O(MR)`$ others at cost $`O(M)`$ each. Hence

```math
                 P=O(R^2+M^2R)=O(M^4).                              \tag{19}
```

Equations (17) and (19), with $`C_0`$ large, give $`\|u\|_\infty\le C e^{-c M^3}`$, proving the upper half of (3). In particular the count of measurements is of the same order as the guaranteed negative log of the shape error; they do not have to be at known angles on either candidate.

### 6. Perturbations small at every visit

Fix s and a reference D in the class with strict margins. A useful inequality for **arbitrary** cyclic words is the following. Increase the support function of D by a nonnegative real analytic function u, small enough to preserve the class, and denote the new table with a tilde. At all visits to 3 by the original orbit list the outward normal angles $`\theta_i`$, with multiplicities. Then

```math
        0\le L_D(w)-L_{\widetilde D}(w)
                      \le 2\sum_i u(\theta_i).                        \tag{20}
```

Indeed the old polygon remains feasible. The convex length function in all vertices is bounded below by its tangent plane there; the gradient at each vertex is minus the outward normal times twice a cosine, proving the other bound by minimization of the linear terms. This uses only old angles. In particular it does not estimate the displacement of any perturbed periodic orbit.

For any list of q real angles $`\alpha_i`$ with repetitions allowed, use

```math
        u(\theta)=\epsilon_0
             \prod_{i=1}^q\frac{1-\cos(\theta-\alpha_i)}{A}.          \tag{21}
```

Take $`A>2+\cosh a`$ and a fixed sufficiently small $`\epsilon_0>0`$. This is nonnegative on the real circle and bounded by $`\epsilon_0`$ in the strip, hence also has sufficiently small real derivatives up to order two by Cauchy's estimate. The perturbed function is indeed a support function: $`h+u+(h+u)''>0`$ gives a regular positively curved boundary by the support parametrization, whose derivative is a positive multiple of $`n'`$; each direction has a unique supporting point by the sign of the derivative of the projection. Strict margins give membership in the class. On the real circle

```math
                 \|u\|_\infty\ge\epsilon_0 e^{-C q},                  \tag{22}
```

by integrating its logarithm, since $`\log(1-\cos\theta)`$ is integrable. Each factor is bounded by one and decreases at least quadratically as its indicated angle is approached.

For any N chosen words from $`\mathcal W_s`$, use all their original visit angles in (21), at most $`sN`$ factors. This gives exactly the same N answers by (20), and separation at least $`\epsilon_0 e^{-CsN}`$. Even an adaptive choice can be met by first answering according to D and then constructing the other body.

We prove the lower bound at finite H with no limit on N. The point is to place few factors in (21) but to make this perturbation exponentially small on the entire set of visit angles for $`\mathcal W_s`$. Fix $`1\le r\le s`$ occurrences of 3. The r cyclic gaps between successive occurrences each contain an alternating word of 1's and 2's starting with one of two choices. Let the numbers of these intervening letters, **sorted** into increasing order, be $`k_1\le\cdots\le k_r`$. Put

```math
      R_i=\left\lceil H^{\,2^{i-1}/2^r}\right\rceil,\qquad 1\le i\le r.
```

If every $`k_i\le R_i`$, there are at most $`C_r\prod_iR_i`$ words, also counting all choices of cyclic gap order. Include every corresponding visit angle. Otherwise let i be the first violation, $`k_i>R_i`$. Record the $`i-1`$ shorter gaps in their places with their full letter strings. On all remaining gaps record just the first and last letter. There are at most $`C_r\prod_{j<i}R_j`$ such records including the choice of a distinguished visit.

At that visit the record determines the full two-sided itinerary through at least radius $`R_i`$, since each incompletely recorded gap has more than $`R_i`$ alternating letters. Equivalently, trace left and right through the short gaps and continue without another 3 along the first long gap encountered in each direction. The resulting two-sided word is admissible. By the exponential coding estimate [A, §2], or the two-ended argument of Lemma 3, the angle on the true orbit is within $`C e^{-c R_i}`$ of the angle at time zero of this representative word on the original table. Include this one angle in (21) with multiplicity $`\lceil C' H/R_i\rceil`$ for each record. By quadratic vanishing, choosing $`C'`$ large makes $`u\le e^{-2H}`$ at every corresponding visit, for all sufficiently large H. The factor count for this part is

```math
          O_r\left(\frac{H}{R_i}\prod_{j<i}R_j\right)
                      =O_r(H^{1-2^{-r}}),                            \tag{23}
```

the same order as for the completely recorded words. Taking the union for all i and all $`r\le s`$ costs $`O_s(H^{1-2^{-s}})`$. Words with no visits have unchanged length. Thus (20) gives discrepancies at most $`e^{-H}`$ simultaneously on the whole list, while (22) gives the required separation. In the adaptive formulation with tolerance $`e^{-H}/2`$ the same construction actually gives discrepancies below that tolerance and the original replies may again be used. Together with the N-word obstruction this proves all stated lower bounds.

The powers in (3) belong to the number of visits, not the number of adjustable obstacles: no motion and no other geometric unknown were used. The one-sided placement hypothesis enters precisely in taking the same sign in (9). The many-word lower bound is local even with that sign fixed.
