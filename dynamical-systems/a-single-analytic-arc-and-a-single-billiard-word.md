# A single analytic arc and a single billiard word
## Moving just one of three unknown scatterers

*Research draft. Proposed proof; no claim of external review, formal verification or priority.*

> **导读**　三座障碍物的形状和位置都不知道。只移动第三座，只测一条六段光路的总长。移动甚至可以限制在一小段处处正曲率、没有自交的多项式轨迹上，不需要测出射角或横向导数。本文给出一条通用的轨迹公式，小到什么程度才够取决于允许的桌子类。
>
> 起作用的并不是多项式轨迹在实平面上兜圈子。把时间暂时看成复数，同一条轨迹会从四个方向穿过起点。三座障碍物对长度的影响可拆成三个单变量函数，每阶恰好出现三个线性形式的幂。四个方向既能分离这些幂，又能使三份未知量轮流占主导。第二点是有限精度恢复的关键。
>
> 还可把任意给定的小平滑位移在有限阶导数意义下改动任意少，保留在起点的指定有限阶导数，得到有同样识别能力的多项式轨迹。这不是说每一条解析轨迹都足够。

### 1. The question and results

Let $`D_1,D_2,D_3`$ be labelled, pairwise disjoint compact convex bodies with interior in the plane, with real analytic regular boundaries and strictly positive curvature. No line meets all three. Consider the billiard in their exterior. Move only the third scatterer by a known translation $`u`$ near zero. Our only measurement is the length $`2f(u)`$ of the periodic trajectory with itinerary

```math
                         3\,1\,3\,1\,2\,1 .                        \tag{1}
```

This is $`\ell_{1,2}`$ of [Osterman, *On length spectrum rigidity of dispersing billiard systems*, author version, pp. 2–3](https://arxiv.org/pdf/2208.12244). In the problem of §6, Conjecture 3, p. 24 there, separate displacements of the scatterers are allowed in a submanifold. We give a class of one-dimensional real analytic submanifolds which suffice even with the single word (1). This does not settle the static question or give the result for an arbitrary prescribed submanifold.

Throughout, common translation is immaterial. Put

```math
 n(a)=(\cos a,\sin a),\qquad T(a)=n'(a),\qquad
 C_i(a)=h_i(a)n(a)+h_i'(a)T(a),\qquad \rho_i=h_i+h_i'' .
```

Here $`h_i`$ are the support functions, $`C_i`$ the support points and $`\rho_i>0`$. For distances normalize by $`C_3(0)=0`$, and let $`d_0`$ denote the maximum of the three Hausdorff distances in that frame, equivalently the maximum of the three uniform distances of supports on the circle. A compact class means a set of normalized tables as above whose support triples are compact in uniform norm on a fixed closed strip $`|\Im a|\le\sigma`$, $`\sigma>0`$, holomorphic inside.

**Theorem 1.** Fix such a compact class. Put

```math
              X(t)=t(1+t^2)(1+t^2/4)(1+t^2/9),
 \qquad \gamma(t)=\epsilon\big(X(t),\,X(t)t^2+X(t)^2\big).        \tag{2}
```

For every sufficiently small fixed $`\epsilon>0`$, the following hold.

1. The values of $`f(\gamma(t))`$ on **any** sequence of distinct real parameters tending to zero determine the table up to common translation. Only a short regular arc about zero is needed. It has positive curvature and is a graph without self-intersections.
2. At any table in the class, a differentiable deformation in $`C^3`$ of the supports with first variations holomorphic on the given strip preserves these values to first order only for a common translation to first order. The deformation need not stay in the class.
3. In any sufficiently short fixed interval about zero, for every N one can prescribe N settings, independent of the table, such that

```math
            d_0\le C\big(e^{-cN}+\delta^c\big)                     \tag{3}
```

if the two measurements at each setting differ by at most $`\delta`$. Constants can depend on the class, motion and interval. On some compact classes the worst indistinguishable distance with error $`e^{-H}`$ has order $`\exp[-\Theta(\min(N,H))]`$, even allowing deterministic adaptive selection in the interval.

The conclusions for one arc are robust in a complex neighborhood specified below. The smallness restriction on $`\epsilon`$ concerns the validity of analytic continuation along a **fixed finite** complex path. No measurement at a complex position or outside the given real interval is required.

**Theorem 2.** Fix a compact class. Let $`g:[-1,1]\to\mathbb R^2`$ be a smooth motion, $`g(0)=0,\ g'(0)\ne0`$. Suppose its values lie in a sufficiently small disk about zero for this class. Given any $`k\ge1`$, we may approximate g arbitrarily closely in $`C^k[-1,1]`$ by real polynomial motions through zero with exactly its jet through order k at zero, for which the conclusions 1, 2 and estimate (3) of Theorem 1 hold on short arcs. Here regularity is automatic locally, not necessarily positive curvature. In particular the motions can have arbitrarily high finite order of contact with a straight line. If g is a regular embedding on the full interval we can retain that property as well.

Our input is [A, *A six-bounce response determines three analytic scatterers*](a-six-bounce-response-determines-three-analytic-scatterers.md). Its Theorems 1–3 imply that the full two-variable germ of f determines the table and detects all infinitesimal changes modulo translation, and that a uniform bound $`\eta`$ on discrepancies on a fixed small **disk** gives $`d_0\le C\eta^c`$. We use also the direct geometric formulas in A, §2. Its reduction to two lines uses the gradient and the Hessian in the plane; the value-only path there is not analytic at zero. Our problem is to recover the full germ stably from **values alone** on an analytic arc.

### 2. A stationary value with three profiles

We give details of the local model, including the lower-order terms of importance for comparing different tables. By A, §2,

```math
    f(u)=\min\{|z-P|+|z-B|+|B-Q|:
                  P,B\in D_1,\ z\in D_3+u,\ Q\in D_2\}.           \tag{4}
```

Indeed the path between its two free endpoints is doubled by reversal. Convexity, strict convexity of the bodies and the no-line property give a unique minimizer with nonzero normal gradients; the arclength Hessian is positive definite. The formula and the minimizer extend holomorphically to a common complex ball about zero for the class. This follows from the analytic implicit equations at the real solutions, compactness and nonzero real chord lengths, as in A, §6. We take the ball small enough that the real motions in it remain admissible.

Write $`n(a),n(b)`$ for the directions from P and B towards z. They are neither equal nor opposite. The latter would place z in $`D_1`$. Equality would give the same first encounter with $`D_1`$ by the backwards ray, hence normal incidence at B and a line through all three. We have

```math
               \nabla f(u)=n(a)+n(b),\qquad
               c=(a+b)/2+\pi,\quad z=C_3(c)+u,                     \tag{5}
```

using lifts with $`|a-b|<\pi`$. Write $`a_*,b_*,c_*`$ for the angles at zero. For this local argument translate all bodies so that **the minimizing z at zero is the origin**, independently in each table.

Use the two profiles, near $`a_*,b_*`$ respectively,

```math
   p(a)=h_1(a),\quad
   q(b)=\max_{B\in D_1,\ Q\in D_2}
                     \{n(b)\cdot B-|B-Q|\}.                        \tag{6}
```

At $`b=b_*`$ the maximizing points are those in (4), by the first order conditions for concave maximization. The gradients are nonzero, hence uniqueness by the midpoint test and local analyticity by strict definiteness on the boundaries, which also persist nearby. At zero translation $`p'(a_*)=q'(b_*)=0`$: each intercept against $`T(a_*)`$ or $`T(b_*)`$ is that of the origin. Also $`p''(a_*)>0`$ since $`p(a_*)=-|P|`$. We have $`q''(b_*)>0`$ since the fixed-point second derivative of the maximand is $`-n(b_*)\cdot B=|B|`$ and the maximizing value touches this lower function from above.

Put

```math
 \begin{split}
  X_1&=x,\qquad X_2=y,\qquad X_3=(x+y)/2,\\
  P_1(x)&=p(a_*+x)-p(a_*),\quad
  P_2(y)=q(b_*+y)-q(b_*),\quad P_3(v)=h_3(c_*+v),\\
  m(x,y)&=2\cos((a_*-b_*+x-y)/2),\\
  W(x,y)&=n(a_*+x)+n(b_*+y).
 \end{split}
```

All three $`P_i`$ start at degree at least two and have positive second derivative, including $`P_3''(0)=\rho_3(c_*)`$. Then

```math
 \begin{split}
 f(u)&=\operatorname{stat}_{x,y}\mathcal B(u,x,y),\\
 \mathcal B(u,x,y)
    &= f(0)+u\cdot W(x,y)
                -P_1(x)-P_2(y)-m(x,y)P_3((x+y)/2).                \tag{7}
 \end{split}
```

Indeed $`f(0)=-p(a_*)-q(b_*)`$. Project the first two chords towards z on the two directions. After minimizing their projected sum and the last length we obtain the lower bound in (7); equality holds at the actual directions by the same first order conditions. At zero the stationary pair is zero and the angle Hessian is minus

```math
 L=\operatorname{diag}(P_1''(0),P_2''(0))
                 +\tfrac14 m(0,0)P_3''(0){\bf 1}{\bf 1}^{\,t},
        \qquad {\bf 1}=(1,1)^t.                                   \tag{8}
```

This is positive definite. Thus all the formulas hold as analytic germs, with a unique stationary branch near zero. A swap of the two angles and the two corresponding profiles is harmless in (7); we need not identify the two rays at this stage.

Let $`A_i`$ be the linear term, in u, of $`X_i`$ along this stationary branch. With $`V=(T(a_*),T(b_*))`$ the matrix of two columns, implicit differentiation gives

```math
   \binom{A_1}{A_2}=L^{-1}V^t,\qquad A_3=(A_1+A_2)/2,\qquad
                    \nabla^2 f(0)=VL^{-1}V^t .                     \tag{9}
```

In particular the three forms are pairwise nonproportional, since V is invertible. The Hessian, with (5), determines L and all three profile second derivatives once the ordering is fixed. These analytic functions on small complex disks, and their derivatives on smaller disks, are uniformly bounded and continuous in the tables locally, by compactness and the same implicit argument as for (4).

### 3. Four projective directions

Here are two facts for any three nonzero, pairwise nonproportional real linear forms $`A_1,A_2,A_3`$ in two variables and four nonzero real vectors $`v_1,\ldots,v_4`$ of distinct projective directions.

**Lemma 1.** For every integer $`k\ge2`$ the four by three matrix $`(A_j(v_i)^k)`$ has column rank three.

*Proof.* By changing coordinates and scaling each column, the three forms can be taken to be $`X,Y,X+Y`$. Any nontrivial linear combination of their kth powers is a nonzero homogeneous polynomial by the cross term. It has at most three distinct real projective zeros. Indeed, in the chart $`Y=1`$ use

```math
             g(X)=aX^k+b(X+1)^k+c .
```

If ab is nonzero, the zeros of $`g'`$ correspond to $`(X/(X+1))^{k-1}=-b/a`$, with at most two real roots. If infinity is a zero of the homogeneous polynomial then $`a+b=0`$, so one candidate, the ratio 1, is unavailable and $`g'`$ has at most one finite real zero. Rolle's theorem suffices. If ab vanishes the assertion is direct. $`\square`$

**Lemma 2.** Select three of the directions and order them, writing them now as $`v_1,v_2,v_3`$. The selection can be made so that $`A_i(v_i)\ne0`$ and there exist positive radii $`r_i`$ and $`0<\kappa_0<1`$ such that

```math
                 \frac{|A_j(v_i)|}{r_j}
                    \le\kappa_0\frac{|A_i(v_i)|}{r_i},
                         \qquad j\ne i .                          \tag{10}
```

*Proof.* First we can find two rows such that on these rows every two by two submatrix of $`(|A_j(v_i)|)`$ has unequal diagonal and off-diagonal products. Indeed, for a pair of columns j and l, equality of those products for distinct directions is pairing under a projective involution: the ratio $`A_j/A_l`$ is sent to its negative. Zeros and poles cannot pair with another direction, and the involution makes at most two pairs among the four rows. If all six pairs of rows failed the test, each of the three involutions would give two pairs, hence preserve the four-element set. Two of the involutions have exactly one common fixed point. Taking it to infinity in a real projective coordinate makes these two maps $`z\mapsto d-z`$ with different d, since each is nonidentity of order two. Their product is a nonzero translation, which cannot preserve a set of four points. This proves the claim.

For the two selected rows, let $`c_j`$ be the larger of the two products omitting column j. Each $`c_j>0`$ by strictness. For each of these two rows v there is a tie at the maximum of $`c_j|A_j(v)|`$: these are the best products for the three possible assignments of a duplicate row, and the two identical rows can exchange their assigned columns.

There are at most **three** projective directions with a tie. Regard the forms as points in the dual plane and take the convex hull of the six points $`\pm c_j A_j`$. It is a centrally symmetric polygon of positive area, and a tie requires an edge normal, counted modulo sign. Thus one of the four original rows gives a unique maximum, and is different from the two selected rows. Adjoin it to them. The absolute three by three matrix on these rows has a unique maximizing permutation for the product: first assign the new row by that unique maximum, then use the strict two by two choice. The product is positive.

Reorder the rows to put this permutation on the diagonal. Each directed cycle of off-diagonal positive entries then has strictly negative sum of the costs

```math
                           \log |A_j(v_i)/A_i(v_i)|
```

on its edges $`i\to j`$. Add the same small positive number to each cost, retaining negative cycle sums. Take $`\log r_j`$ to be the maximum path cost ending at j, allowing an empty path and any start. Cycles can be deleted, so this is finite. Appending an edge gives (10), with zero entries automatic. $`\square`$

The two assertions have different uses. The first will eliminate all possible initial Taylor terms, while the second will prevent high terms from spoiling estimates even when all fixed orders of a sequence of differences tend to zero.

### 4. Four branches of a motion

Here we give a sufficient condition on a motion $`\gamma`$ real analytic about zero. It maps zero to zero. Assume it extends holomorphically to a connected complex neighborhood of a compact connected set K of parameters containing a real interval about zero. Assume the images there lie in a complex ball about zero as in §2. It is enough to impose this on K and shrink the neighborhood. Suppose there are four points $`t_i`$ in K at which

```math
                \gamma(t_i)=0,\qquad \gamma'(t_i)=d_i v_i,
        \quad d_i\in\mathbb C\setminus\{0\},\quad v_i\in\mathbb R^2,  \tag{11}
```

where the vectors give four distinct projective directions. Call this the branch condition. We can use $`t=t_i+z/d_i`$ on each branch so its tangent vector is $`v_i`$. All jets below are holomorphic jets. Only the vectors in Lemmas 1–2 have to be real.

Suppose the measured values agree on a sequence as in Theorem 1. By the identity theorem for functions of one variable they agree on all four branches. Thus the two values $`f(0)`$ agree, and so do their gradients and Hessians at zero: one recovers each linear evaluation and then each quadratic evaluation, subtracting the known contribution from the acceleration of the branch. A nonzero binary homogeneous polynomial of degree at most two cannot vanish at four projective points. By (5), (8), (9) we can order the rays at the second table to match the first, and then the central angles, all three profile second derivatives and the three forms $`A_j`$ agree.

If the three profiles do not all agree, take the first degree $`k\ge3`$ at which they differ, and denote the differences of coefficients by $`b_j`$. The degree k difference of the stationary values in (7) is

```math
              -b_1 A_1^k-b_2 A_2^k-m(0,0)b_3 A_3^k .              \tag{12}
```

Indeed interpolate the profiles linearly. The central Hessian is fixed, so on a common small neighborhood the stationary branches exist throughout the interpolation and have the same linear parts. Differentiate the value with respect to the interpolation parameter, using stationarity, then integrate. The difference starts no earlier than degree k. On the four branches that term vanishes at the four specified vectors. Lemma 1 and $`m(0,0)>0`$ give a contradiction. Consequently the **full** f germs agree, so A, Theorem 1, gives the conclusion.

Exactly the same proof applies to first variations: the variation of the measurement extends analytically on the required branches if their images are in a ball of continuation for the variation. Here and throughout we shrink the common ball in §2 so that the normal angles of the optimizing points stay inside the given strip. The first variation of (4) is just a sum of the support variations there multiplied by the negative normal gradient magnitudes, so it continues to this ball (take the analytic square roots through the positive magnitudes). No bound on the strip norm of each variation is needed. Within the ball the first variation of the gradient fixes the angle variations to be zero by invertibility of V. With zero first variation of the Hessian, (8) and (9) give zero first variations of all profile second derivatives. Formula (12) follows directly from stationarity for the first possible varying degree. Thus A, Theorem 2, applies.

### 5. Stability even if the branches move

The branch condition gives a uniform local estimate. We prove a slightly stronger version useful for implementation. Fix a motion satisfying the condition. Take a relatively compact connected open neighborhood U of K with closure inside the domain of continuation, mapped strictly inside the common ball in §2. Shrink U in preparation if necessary. Consider also real motions $`\omega`$ holomorphic near $`\overline U`$, sufficiently close to $`\gamma`$ there in the uniform norm. They need not have common complex crossings. We compare readings for two different tables at **the same** motion $`\omega`$.

We claim that on a fixed sufficiently small complex ball of u's

```math
       \|f-\widetilde f\|\le C\eta,\qquad
   \eta=\sup_{t\in U}|f(\omega(t))-\widetilde f(\omega(t))| .        \tag{13}
```

All norms of one-variable analytic functions below are sup norms on disks centered at zero. The complex values in (13) are an intermediate estimate; we recover a power of this accuracy from real readings in §6.

First fix a limiting table. Use the ordering of the actual rays in (4) on a neighborhood of that table, with continuous local lifts, for both members of each pair. Take the motion and this table at their limiting values. Apply Lemma 2 to (9) with the directions of (11), keeping the chosen three branches, and use the radii there multiplied by a common small number. Retain the notation $`r_i`$ for the resulting radii. The four branches are defined on parameter disks with closures in U. We make the radii small enough that:

* all profiles for nearby tables have a uniform bound on disks of radii $`8r_j`$;
* for the limiting table on each selected branch i, every $`|z|\le r_i`$ is realized as $`X_i=z`$ on a smaller parameter disk, and at that parameter $`|X_j|\le\kappa_1 r_j`$ for all $`j\ne i`$, with a fixed $`\kappa_0<\kappa_1<1`$.

Indeed use the local analytic inverse for $`X_i`$, whose derivative on the branch at the crossing is nonzero, followed by (10) for the first term of each other component. We can take strictly larger inverse image ranges, still inside the parameter disks. Thus these latter properties persist for the first table of a nearby pair and the perturbed motion, with $`\kappa_1`$ enlarged slightly but still less than one. This follows by the inverse theorem on smaller disks or Rouché's theorem with a uniform margin. There is no demand that the perturbed branch pass through zero.

Use $`\Delta`$ for a difference between the two tables in this neighborhood. Define

```math
 E=\max\left\{|\Delta f(0)|,\ |\Delta a_*|,\ |\Delta b_*|,
                       \ \max_j\|\Delta P_j\|_{r_j}\right\}.
```

We show

```math
                             E\le C\eta .                          \tag{14}
```

Otherwise take a sequence of pairs tending to the limiting table and motions tending to $`\gamma`$ with $`E>0,\ \eta/E\to0`$. Then $`E\to0`$. Divide all the differences entering E by E. After a subsequence these converge, the profiles locally uniformly on the **open** disks, by boundedness there.

On smaller parameter disks about each of the four points in (11), the stationary arguments on both tables are strictly inside these disks of radii $`r_j`$, with a fixed margin. Divided differences of responses consequently converge there to the linearized expression from (7) with the limiting normalized variations. To see this explicitly, let $`\xi=(x,y)`$ be the stationary pair at the first table. Compare both objectives at this same pair. The error relative to the difference of stationary values is at most a constant times the square of the difference of angular gradients at $`\xi`$: the Hessians stay close to a fixed invertible matrix, so integration along the segment controls the displacement by the gradient difference, then Taylor's formula applies. This works on complex disks by shrinking them. Here the gradients differ by $`O(E)`$ by Cauchy. The remaining comparison at the same arguments gives the ordinary linearization, since (7) is linear in the profiles and analytic in the central angles.

The limiting linearized expression vanishes on the four branches since $`\eta/E\to0`$. The calculation in §4 is local to the profiles: it needs only that the varying profiles have no constant or linear coefficient, not that they arise from an actual variation of scatterers. Thus the limiting scalars and all three limiting profile functions vanish. In particular, along the sequence,

```math
        |\Delta f(0)|+|\Delta a_*|+|\Delta b_*|
                +\sum_j\|\Delta P_j\|_{\kappa_1r_j}=o(E).           \tag{15}
```

It remains to exclude loss of the normalized differences at the edges of the disks. By three circles at $`r_j,2r_j,8r_j`$, the differences and their first derivatives on disks of radii $`3r_j/2`$ are $`O(E^{2/3})`$, by Cauchy for the derivatives. For each $`i=1,2,3`$ use the selected inverse above to realize **any** $`|z|\le r_i`$ as $`X_i=z`$ on the first table. The comparison at the same stationary pair is still legitimate; the other table's stationary pair stays close by continuity, with uniformly regular Hessians. Now its cost is $`O(E^{4/3})=o(E)`$, since the gradient difference is $`O(E^{2/3})`$. The data discrepancy is at most $`\eta=o(E)`$. All terms in the objective difference except $`\Delta P_i(z)`$ with its multiplier are $`o(E)`$ by (15). The multiplier is one or m, uniformly separated from zero in absolute value. This proves $`\|\Delta P_i\|_{r_i}=o(E)`$ as well, a contradiction. The argument proves (14) in a neighborhood of each limiting table and motion.

In particular, (7) gives (13) on a small ball locally: choose the ball so the arguments lie well inside the disks and use the same stationary comparison there. To make (13) uniform use a finite cover of the diagonal in the compact class of pairs. Off these neighborhoods the exact result of §4 and compactness give a positive lower bound on $`\eta`$ for the original motion, hence also for all sufficiently close motions. This proves (13). This argument is why no rule for deciding which one of the two directions in (5) is the reflected ray is needed in the stability step.

The same estimate for the linearized response holds on a small ball, with the right side $`C\sup_U|\dot f(\omega(t))|`$, for the same type of neighborhood of motions after possibly shrinking it. Indeed normalize the variations of the scalars and profiles by their maximum as in E. If they all vanish, the result holds immediately. Otherwise a failing sequence gives normalized variations tending to zero on the contracted disks by the same argument on the four branches. At the outer disks use the exact linearization at the base stationary arguments, now without any quadratic error. Again this contradicts the normalization. This proves infinitesimal uniqueness for the nearby motions by A, Theorem 2, and the identity theorem.

### 6. Real measurements and the polynomial in (2)

We recall the elementary passage to a complex estimate for clarity. Assume U was taken inside a slightly larger connected open set on which the original motion stays strictly inside the ball in §2. For uniformity allow perturbations small on the closure of that larger set, itself relatively compact in the original domain. Both responses remain uniformly bounded and holomorphic there. For any sufficiently small prescribed real interval about zero choose a closed subinterval of length l near its center. At N equally spaced nodes on the subinterval take the measurements. From these nodes one can use m nodes, $`2\le m\le N`$, with consecutive separations at least $`l/(2m)`$, by taking a regular integer stride. Lagrange interpolation on the complex disk of radius l about the center gives a bound $`C^m\delta`$ for the interpolant of the response differences. Indeed on the jth basis polynomial the denominator has magnitude at least

```math
                  (l/(2m))^{m-1}(j-1)!(m-j)! .
```

The analytic interpolation remainder is $`O(2^{-m})`$ there by the contour formula using a circle of radius $`8l`$ in the larger set. Take m of order $`\min(N,c_0\log(1/\delta))`$, with $`c_0`$ sufficiently small, using N for exact data. Small bounded m are harmless. A finite chain of disks and the three-circles inequality propagate this bound to $`\overline U`$, giving

```math
                          \eta\le C(e^{-cN}+\delta^c).              \tag{16}
```

With (13) and the disk estimate from A, this proves (3).

For (2) use

```math
                 K=[-1,1]\ \cup\ i[0,3]
```

in the complex parameter plane. Its image and the image of a fixed small neighborhood lie in the ball for sufficiently small fixed $`\epsilon`$. The four simple roots $`0,i,2i,3i`$ of X give tangent directions

```math
                             (1,-j^2),\qquad 0\le j\le3 .
```

The term $`X^2`$ affects none of them. On the real axis $`X'>0`$, and the determinant of the first two derivatives at zero is $`2\epsilon^2>0`$. Thus the short real arc has all required properties. The argument also works on **four arbitrary regular analytic arcs through zero of distinct tangent directions**, measuring on all four, by taking the local comparisons on their separate disks. In this last version the infinitesimal assertion allows arbitrary real analytic first variations since only continuation at zero is needed.

For the obstruction in Theorem 1, start with a fixed admissible triple and, in the normalization $`C_3(0)=0`$, allow all sufficiently small perturbations of its third support bounded on a wider strip. Take the compact closure on a narrower closed strip, keeping the normalization. Strict curvature, disjointness and the no-line condition persist by smallness. A nonnegative increment v of this support decreases the length in (1) by an amount between zero and $`4v(c)`$, where c is the old minimizing angle. This follows from inclusion and (4): the ambient supporting plane of the convex length sum at its old minimizer bounds the improvement by the normal gradient magnitude times v, at most $`2v(c)`$ for the half length. Thus an increment zero at that angle preserves the reading exactly.

Run the N choices on the reference table. For their old third angles $`c_i`$ use

```math
     v(a)=c_1^*\frac{1-\cos a}{D}
                \prod_{i=1}^N\frac{1-\cos(a-c_i)}{D}
```

with D fixed sufficiently large for the wider strip and $`c_1^*>0`$ small. It gives the same transcript, even adaptively, and its maximum on the real circle is at least $`c e^{-CN}`$, by integrating its logarithm (the mean of $`\log(1-\cos a)`$ is $`-\log2`$). For a noise obstruction use instead $`v=c_2^*e^{-H}(1-\cos a)`$ with $`c_2^*>0`$ small. This proves the final rate in Theorem 1.

### 7. Inserting branches while preserving a real jet

We prove Theorem 2 by inserting three complex returns. First approximate the motion in $`C^k`$ by a real polynomial G with the required k-jet at zero. For example approximate its kth derivative uniformly by polynomials, correct the constant for equality at zero, and integrate k times with the assigned initial values. Take the approximation close enough that G still stays in a smaller ball than the one available for continuation in §2.

Choose three nonzero real vectors $`v_j`$, $`1\le j\le3`$, whose projective directions together with that of $`G'(0)`$ are distinct, and choose distinct $`\alpha_j`$ in $`(1/4,3/4)`$. For a small fixed $`\tau>0`$ and a large integer M put

```math
                  Z(t)=\frac{(1-t^2)^M-1}{(1+\tau^2)^M}.
```

On the real interval $`[-1,1]`$, Z tends to zero in $`C^k`$, since the derivatives of the numerator grow at most polynomially in M there. On the imaginary segment $`i[0,\tau]`$, Z is real, strictly increasing in the imaginary part and reaches $`1-(1+\tau^2)^{-M}`$. Thus

```math
              Z(i y_j)=\alpha_j,\qquad
                      0<y_j<\tau,\qquad Z'(i y_j)\ne0
```

for large M. Choose real affine vector polynomials $`B_j(t)`$ so that

```math
                       B_j(i y_j)= i y_j v_j-G(i y_j).
```

The constants are $`O(\tau^2)`$, the slopes $`O(1)`$, by taking real and imaginary parts and using $`G(0)=0`$.

Take the following fixed scalar polynomials:

```math
 Y(z)=\prod_{j=1}^3\big(1-(z/\alpha_j)^{k+1}\big),\qquad
 L_j(z)=(z/\alpha_j)^{k+1}
                          \prod_{l\ne j}\frac{z-\alpha_l}{\alpha_j-\alpha_l}.
```

Use the motion

```math
              \gamma_M(t)=Y(Z(t))
                  \left(G(t)+\sum_{j=1}^3 L_j(Z(t))B_j(t)\right).    \tag{17}
```

It has the assigned jet, since $`Z(0)=0`$ and $`Y-1,L_j`$ vanish through order k at zero. It tends to G in the stated real norm. It has the desired simple branches at the three $`i y_j`$, since Y has simple roots there in the Z coordinate and the vector in parentheses is $`i y_j v_j`$. Its real crossing at zero supplies the fourth branch.

On the entire imaginary segment (17) is $`O(\tau)`$, uniformly in large M, because the arguments of Y and the $`L_j`$ belong to $`[0,1]`$. Choose $`\tau`$ sufficiently small, then M large. We have the branch condition on the union of the real interval and imaginary segment, with a possibly very narrow open neighborhood by continuity. Sections 4–6 apply. Regular embeddings of a compact interval persist under sufficiently small $`C^1`$ changes: use a positive projection of the derivative locally and compact separation for nonlocal parameter pairs. This proves Theorem 2. $`\square`$

The robustness in §5 uses a uniform bound on a **complex** neighborhood. The density in this last construction concerns real $`C^k`$ norms and does not give a common stability exponent for the approximating motions.
