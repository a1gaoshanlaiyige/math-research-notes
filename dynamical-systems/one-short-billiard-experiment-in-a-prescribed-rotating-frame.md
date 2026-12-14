# One short billiard experiment in a prescribed rotating frame
## Absolute placement and shape from a single scalar response

*Research draft. Proposed proof; not externally reviewed or formalized. No priority claim.*

> **导读**　三座解析凸障碍物，位置和形状都不知道。只给第一座一个极小的运动，另两座不动。测量值始终是同一条六段周期光路的总长度。可以把运动选成一条多项式平移曲线，同时把转角预先规定为时间的任意小的非零倍数。这样，在任意短的时间区间内，就能同时确定三座障碍物的形状、朝向和**绝对位置**。如果不要转动，能确定到共同平移。
>
> 平移曲线可以在任意给定的有限阶导数意义下贴近原来打算做的运动。不能由此推出每一条给定的曲线都够用。证明把时间作复延拓，走到形式上很远的几处位置。在那里，两个接触方向在一阶看来完全一样，却在二阶分开。利用两种不同的相位，可以让任意一座的支撑函数在复带边缘被读出，同时让其余项都落在内部。实际测量只需原来的小实区间，不需要复数位置、远距离移动或测导数。还可以预先规定平移速度的大小，只设计行进方向。

### 1. Statement

A table consists of three labelled, pairwise disjoint compact convex bodies $`D_i\subset\mathbb R^2`$ with interior, real analytic boundaries of positive curvature, and no line meeting all three. Write $`n(a)=(\cos a,\sin a)`$, $`h_i(a)`$ for the support functions and

```math
                    C_i(a)=h_i(a)n(a)+h_i'(a)n'(a)
```

for the support points. Fix a class of these tables compact in the uniform norm of the three supports on a closed strip $`|\Im a|\le\sigma`$, $`\sigma>0`$, with holomorphy in the interior. The smallness requirements on the **real** motions below only depend on this class. In particular every actual measurement is made with positive separation and no eclipse.

Let $`R_\theta`$ be planar rotation about the known origin. At time t the bodies are

```math
 R_{\omega_1(t)}D_1-u(t),\qquad
 R_{\omega_2(t)}D_2+d_2(t),\qquad
 R_{\omega_3(t)}D_3+d_3(t).                                        \tag{1}
```

All commands vanish at zero and are sufficiently small on $`[-1,1]`$. The angles and $`d_2,d_3`$ are **prescribed real analytic functions**, on a neighborhood of that interval. We are free only to adjust the two coordinates of u. Use the length $`\ell(t)`$ of the periodic exterior ray with itinerary

```math
                             3\,1\,3\,1\,2\,1 .                      \tag{2}
```

This is $`\ell_{1,2}`$ in the notation of [Osterman, pp. 2–3](https://arxiv.org/pdf/2208.12244). In §6, Conjecture 3, p. 24 there, one can vary the scatterers by individual direct isometries along a submanifold. Here we give one-dimensional experiments requiring only (2). The motion here is prescribed; the unknowns are the bodies, not the commands.

If $`\omega_1=\omega_2=\omega_3`$ identically, normalize by $`C_1(0)=0`$ on the initial tables: a common translation cannot be detected. In every other case **use no normalization**. Let $`d_0`$ be the maximum of the three Hausdorff distances in these conventions, i.e. the maximum of the three real uniform distances of supports.

**Theorem 1.** Let g be any sufficiently small smooth intended translation command on $`[-1,1]`$, with $`g(0)=0`$. For every integer $`k\ge1`$ one can choose u with real polynomial coordinates arbitrarily close to g in $`C^k`$, with its exact k-jet at zero, so that:

* The values of $`\ell(t)`$ at any distinct real times tending to zero determine the table in the class.
* At every table, a deformation differentiable in $`C^3`$ with first variations holomorphic on $`|\Im a|<\sigma`$ preserves those readings to first order only if the variations of all three supports vanish. In the normalized case the deformation is normalized, or equivalently the assertion before normalization is up to an infinitesimal common translation.
* In any fixed nondegenerate subinterval of $`[-1,1]`$, for each N one can prescribe N times independently of the table and of the error. If two tables have discrepancies of at most $`\delta`$ in (2) at those times then

```math
                     d_0\le C(e^{-cN}+\delta^c)                      \tag{3}
```

with positive constants independent of N and the tables. On some compact classes with absolute error $`e^{-H}`$, $`H\ge1`$, the worst compatible distance has order $`\exp[-\Theta(\min(N,H))]`$, even allowing deterministic adaptive times.

**Theorem 2 (prescribed translation speed).** Keep the same statements, but prescribe in addition a real analytic speed function $`s(t)>0`$ near the interval and suppose $`|g'(t)|=s(t)`$. In place of a polynomial position, take

```math
                 u(0)=0,\qquad u'(t)=s(t)n(\Theta(t))                 \tag{3a}
```

with **polynomial heading** $`\Theta`$. One can still achieve arbitrary $`C^k`$ proximity with the exact real k-jet at zero, and all the measurement conclusions above. In particular one can use a constant-speed curve with a prescribed rotation clock, without reparametrizing that clock.

The first two conclusions in both theorems also hold at any real accumulation point in the interval. The finite list of complex paths and disks used below gives an open condition in the topology of uniform approximation on a **complex** neighborhood, with fixed prescribed commands. There is no uniform bound here on polynomial degree or on the loss in the exponent as the approximation to g improves.

For instance leave bodies 2 and 3 fixed, prescribe $`\omega_1(t)=\alpha t`$ for a sufficiently small nonzero $`\alpha`$, and start with a small straight motion having nonzero derivative. One gets a regular embedded arc in relative configuration space, however short the real measuring interval, determining the initial table **in the fixed frame**. The same statement modulo translation holds with $`\alpha=0`$. Even without rotations, this both confines the motion of the first body to an analytic arc and improves the $`\sqrt N`$ in the exponent in [A, Theorem 2] to N for this particular single mark.

**Companion input.** We use [A, *Moving any one of three scatterers in a marked length experiment*](moving-any-one-of-three-scatterers-in-a-marked-length-experiment.md), Theorem 1 and §§2–5, specifically its result for translating body 1 in an open disk. For a different moving label an explicit small polynomial with four complex returns is studied in [*A single analytic arc and a single billiard word*](a-single-analytic-arc-and-a-single-billiard-word.md). That result is not needed. For (1), the moving first body appears in two different roles even on the path before doubling it. We use continuations to nonreal reciprocal distances rather than a number of directions through the initial position.

### 2. Two calibrations and a remote angular chart

A **fixture** means a fixed value of

```math
                      r=(\omega_1,\omega_2,\omega_3,d_2,d_3).
```

Denote the analytic response at a nearby position by $`F(u,r)=\ell/2`$. Use the zero fixture, and in the unnormalized case also one fixture $`r_*=r(t_*)`$ for a small real $`t_*\in(-1,1)`$ at which two rotation angles are different. Such a choice exists by analyticity, and we take all angles small enough to avoid ambiguity modulo $`2\pi`$.

**Lemma 1.** On a small open disk of u at each of these fixtures the responses jointly separate all the tables. They also separate analytic first variations. Indeed by A at the zero fixture a coincidence forces a common translation c, or its infinitesimal version. At the other fixture the translations $`R_{\omega_i(t_*)}c`$ must then agree. The difference of two distinct planar rotations is invertible, so $`c=0`$. In the normalized case the zero fixture alone suffices. This argument concerns **two disks of possible positions**, not yet measurements along an arc.

We record precisely which continuation of F we use. At the zero fixture put

```math
                         K=D_1-\operatorname{conv}(D_2\cup D_3).
```

On the exterior of K, a connected open set containing zero, the minimum

```math
 \min_{\substack{P,B\in D_1,\ z\in D_3\\Q\in D_2}}
                     (|z-P+u|+|z-B+u|+|Q-B+u|)                       \tag{4}
```

is real analytic, and agrees with F near zero, by A, §2. In brief, none of the legs or vertex gradients can vanish. Strict convexity gives uniqueness and restriction to the boundaries adds a strictly positive diagonal to the positive semidefinite ambient Hessian in arclength parameters. Reflection, with reversal at the two ends, gives (2) near zero. At remote real positions (4) need not be the length of an unobstructed physical path. Along compact paths in that exterior we have local holomorphic continuations in the positions and in nearby fixtures, by the implicit equations, with uniform margins for tables near the given one. Use the boundaries of the transformed bodies in (4) for a nonzero fixture, still leaving $`-u`$ as the separate translation.

For the angular formula set

```math
 \begin{split}
 h(a)&=h_1(a-\omega_1),\\
 g_3(a)&=h_3(a+\pi-\omega_3)-d_3\cdot n(a),\\
 l(a)&=h_2(a+\pi-\omega_2)-d_2\cdot n(a).
 \end{split}
```

Use real angles $`v,w,p`$ of the three directed legs as ordered inside (4). Near a far position $`u=\tau^{-1}n(a)`$, $`\tau>0`$ small, they are all close to a. Define

```math
 x=(v+w)/2,\qquad y=(w+p)/2,\qquad
                  m(v,w)=2\cos((v-w)/2).
```

By the supporting planes at the four vertices, as in A, §3, we have the stationary value

```math
 \begin{split}
 F(\tau^{-1}n(a),r)
    &=\operatorname{stat}_{v,w,p}
     \left\{\tau^{-1}\big(\cos(v-a)+\cos(w-a)+\cos(p-a)\big)-\mathcal H\right\},\\
 \mathcal H&=h(v)+m(v,w)g_3(x)+m(w,p)h(y)+l(p).                      \tag{5}
 \end{split}
```

Here the sum always counts three terms, even at coincidence. For example, replacing the three lengths by projections onto trial directions and minimizing the resulting linear expression gives a lower bound, attained at the actual directions by the vertex conditions. On multiplying the stationary equations by $`\tau`$ their derivative in $`(v,w,p)`$ at $`\tau=0`$ is invertible, with solution $`v=w=p=a`$. Hence (5) continues to small complex $`\tau\ne0`$, a in a fixed strip around the real circle and r small complex. The angular functions themselves extend through $`\tau=0`$. All uses of (5) will be on smaller domains, with fixed local lifts. We also have the usual open position charts because $`(a,\tau)\mapsto n(a)/\tau`$ has nonzero complex Jacobian when $`\tau\ne0`$.

In particular this branch is accessible from the small disk at zero. Choose a strictly separating direction for K and proceed out a real ray to large radius. Vary a on a real circle there, then use (5) with a small imaginary angle and complex $`\tau`$, avoiding zero. These continuations are through compact paths for every fixed destination. The same construction works for all tables in a small neighborhood of the given table, and for small perturbations of each path in complex pose coordinates. This last assertion only concerns continuation **along** the path: cover it by finitely many successive implicit charts, with smaller overlapping charts at their junctions. No global single-valued assertion about arbitrary complex paths is made.

### 3. Three exposures on a complex strip

We give the key geometric observation. For periodic functions use

```math
 \|f\|_d=\sup_{|\Im z|\le d}|f(z)|,
```

and the maximum of these norms for triples. Denote the four arguments at which the **original** supports are evaluated in (5), in order, by

```math
                 v-\omega_1,\quad x+\pi-\omega_3,\quad
                 y-\omega_1,\quad p+\pi-\omega_2.                  \tag{6}
```

The third argument is another evaluation of the first support.

**Lemma 2.** At each base table there is $`0<d<\sigma/10`$ and a finite family of closed complex parameter disks with holomorphic maps from neighborhoods of those disks to remote positions u at zero fixture, reached as in §2. On each disk all four arguments are in $`|\Im z|<2d`$. For every one of the three supports and every point z of $`\Im z=d`$ modulo $`2\pi`$, there is a parameter in the interior of one of these disks with:

1. the designated argument of this support in (6) equal to z (the first argument for $`h_1`$);
2. the other three arguments in $`|\Im z'|\le d-\eta`$, for a fixed $`\eta>0`$;
3. the multiplier of the selected support in (5) bounded away from zero in modulus.

These properties hold in a neighborhood of the table and under sufficiently small uniform perturbations of the disk maps, holomorphic on their interiors and continuous up to their boundaries, including small varying complex fixtures in place of zero. The same finite disks and d work throughout this neighborhood.

**Proof.** At zero fixture put

```math
 P=(h+g_3)',\qquad Q=(h+l)',\qquad
             D=Q-P,\qquad \rho=h+h'' .
```

D is not identically zero: otherwise the supports of the two reflected bodies $`-D_2,-D_3`$ differ by a constant, implying containment, contrary to disjointness. The radius $`\rho`$ is positive on the real axis. Take d sufficiently small in the angular chart of §2 so neither D nor $`\rho`$ vanishes on $`\Im a=d`$. This is possible by isolation of zeros on a compact substrip modulo the period; we need no simple-zero assumption. Also take $`d<\sigma/10`$ and $`3d`$ within the angular strip of (5).

The first displacement of the angles and the first **relative** displacement of the first two are

```math
 \begin{split}
 v&=a-\tau P(a)+O(\tau^2),\qquad w=a-\tau P(a)+O(\tau^2),\\
 p&=a-\tau Q(a)+O(\tau^2),\\
 w-v&=\tfrac12\tau^2\rho(a)D(a)+O(\tau^3).
 \end{split}                                                       \tag{7}
```

To check the last sign, write $`\mathcal H`$ as

```math
 (h+g_3)(v)+(h+g_3)(w)+(h+l)(p)
                         -s_{g_3}(v,w)-s_h(w,p)
```

where $`s_H(b,c)=H(b)+H(c)-m(b,c)H((b+c)/2)`$. Its quadratic term at $`(a,a)`$ is $`(H+H'')(a)(b-c)^2/4`$. The equations are $`\sin(b-a)=-\tau\mathcal H_b`$. Using the first line of (7), all terms in $`\mathcal H_w-\mathcal H_v`$ are $`O(\tau^2)`$ except the derivative of $`-s_h(w,p)`$, contributing $`-\rho(a)(w-p)/2+O(\tau^2)`$. As $`w-p=\tau D(a)+O(\tau^2)`$, this gives (7).

To expose the first support at $`z_0`$ with $`\Im z_0=d`$, first choose the phase of $`\tau`$ so that

```math
           \Im(\tau D(z_0))>0,\qquad
           \Im(\tau^2\rho(z_0)D(z_0))<0 .                           \tag{8}
```

There is always such a choice. On the open half-circle allowed by the first sign, the double angle runs through a full turn apart from one point. Now take the modulus sufficiently small. Vary a near $`z_0`$ to arrange $`v=z_0`$, using the implicit function theorem at $`\tau=0`$. This changes $`a-z_0`$ by $`O(\tau)`$, so (7) shows that p and y are strictly below the top boundary by order $`|\tau|`$, and x is strictly below by order $`|\tau|^2`$. They remain above the bottom boundary. Thus the second visit to body 1 does not interfere.

For the third support replace $`z_0`$ in (8) by $`z_0-\pi`$, reverse just the **second** inequality and impose $`x=z_0-\pi`$. Then v is lower by the second-order effect, and y and p are lower by the first-order one. The coefficient $`m(v,w)`$ is close to two. For the second support impose $`p=z_0-\pi`$ and take $`\Im(\tau D(z_0-\pi))<0`$. All three remaining arguments are then lower by the first-order effect.

For each exposure, let a range over a sufficiently small closed disk about the value just found, keeping $`\tau`$ fixed. The three nonselected arguments remain strictly inside, and all four stay within the wider strip of the lemma. The designated argument has nonzero derivative in a, hence its image covers a neighborhood of $`z_0`$. By the argument principle or Rouché's theorem on a small circle, this covering holds on a smaller neighborhood with room for small uniform perturbations. Take finite subcovers of the top boundary for each support. Shrink the table neighborhood and the tolerated perturbations, using the continuation charts in §2. This proves all assertions. $`\square`$

One sign in (8) is used at first order, the other at second order. Merely sending three directions to their common real limit in (7) would not give the lemma.

### 4. From border tests to finitely many calibrations

We formulate a stability assertion for auxiliary probes. These are analytic values, **not** additional readings.

Take a finite cover of the compact class by neighborhoods as in Lemma 2, shrinking first so each closed patch used is contained in its validity neighborhood. For the patch indexed by j let $`d_j`$ and its disks be as there. By further shrinking and taking a finite cover if needed, include the following margins.

* The routes to the disks in §2 work for the closed patch with uniform neighborhoods. Angular arguments throughout the continuations stay strictly inside the original strip, as can be arranged along the real paths and then in the small strip of (5). In derivative arguments we use only the first variation of the value along these routes.
* At small **real** calibration poses the angular arguments are real, and in a small common complex neighborhood of those poses they are in $`|\Im z|<\min_j d_j/2`$. Here one uses (4) and its regular contact angles; there is no requirement that the far chart (5) work near the starting pose.

Let a finite list of calibration probes be chosen from the small real translation disks of §2, at the one or two indicated fixtures. We allow individual complex pose errors at these probes and uniform errors of the disk maps as in Lemma 2. The perturbations are common to the tables compared. For two tables consider the **largest discrepancy** b among the following:

* values of F on the perturbed calibration list;
* values of F on the perturbed complex disks of every patch containing both tables, taking the supremum over each disk.

Use no disks if there is no common patch. For derivatives use the single table and all its patches, and take the largest modulus of the derivative in place of a discrepancy. We always use the continuations specified above.

**Lemma 3.** There is a fixed finite calibration list, a positive tolerance on all perturbations, and a fixed C such that

```math
                              d_0\le C b.                           \tag{9}
```

For variations described in Theorem 1 we have the analogous bound on the real norm of the support variations by the derivative version of b.

**Proof.** Take increasing finite lists with dense union in the calibration disks, reducing tolerances to zero. First consider pairs. If there is no uniform bound as asserted, take lists going to infinity and counterexamples with $`b/d_0\to0`$, $`d_0>0`$. Passing to subsequences, both tables converge in the compact class. Their limits agree on the unperturbed calibration disks by continuity and density. Thus they are the same by §2. Both sequences consequently lie in a common closed patch for all large indices, using a cover by the interiors of the chosen patches. Fix that patch and write $`d=d_j`$. Put

```math
                      E=\|\widetilde h-h\|_d>0 ,
```

using h here for the triple of original supports. We have $`E\to0,\ b=o(E)`$. The normalized differences $`H=(\widetilde h-h)/E`$ converge, after taking another subsequence, locally uniformly on the open d-strip to a periodic holomorphic triple of real analytic functions on the real circle.

Here are details of the linearization used both inside and at the edge of that strip. The three-lines bound and Cauchy inequalities give, on $`|\Im a|\le2d`$,

```math
           \max_{0\le j\le3}\|\partial_a^j(\widetilde h-h)\|_{2d}
                                  \le C E^{2/3}.                    \tag{10}
```

Indeed use the $`3d`$-strip first, between d and $`\sigma>10d`$, and then shrink. On the terminal disks, (5) has an invertible stationary Hessian and the angles are given by uniformly regular local analytic equations, with all four arguments strictly inside $`2d`$. The implicit shift in angles is $`O(E^{2/3})`$ by (10). Evaluating the perturbed stationary expression first at the old angles therefore incurs error $`O(E^{4/3})`$, by stationarity in the old expression and the derivative bound for the increment. The same holds for the calibrations: in normal-angle coordinates use (4), with the complex length branches chosen by continuation. For example on the real part each vertex gradient is a negative multiple of the outer normal. The variation of that vertex at its fixed angle has normal component the support variation and tangential component the angular derivative, the latter pairing to zero. This identity continues to complex neighboring poses. All constants can be fixed on the closed patch. For the terminal disks the linear part divided by E reads explicitly

```math
 -H_1(v-\omega_1)-m(v,w)H_3(x+\pi-\omega_3)
             -m(w,p)H_1(y-\omega_1)-H_2(p+\pi-\omega_2),            \tag{11}
```

at the angles of the first table.

At the calibration probes the normalized linear parts tend to zero. Thus their analytic limit on the real disks is a vanishing variation of the responses, since all arguments here are in a strictly smaller strip. It is a genuine admissible first-order direction for the separation argument: a small real parameter times the limit triple can be added to the limit supports, preserving curvature and the open geometric conditions. Normalization, when required, holds also for the limit. By §2 the limit triple is identically zero. In particular H tends uniformly to zero on every strictly smaller closed strip.

By periodicity, reality and the maximum principle, one component of H has modulus one somewhere on $`\Im a=d`$. Apply Lemma 2 to expose exactly that argument for the first table at an available parameter of a perturbed disk. In (11) all other terms tend to zero by strict inclusion in a smaller strip. The exposed coefficient is bounded away from zero, a contradiction to $`b/E\to0`$ and (10). This proves (9).

For the derivative bound, if it fails, take one table for each increasing list, and variations with the derivative version of b negligible compared to their real norm. Pass to a limiting table and fix a common patch as before. Divide each variation by its d-strip norm. The compactness argument on smaller strips applies without change; (11) is now exact, with no error from (10). The derivatives on the continuations are obtained by evaluating the variations at the continued contact angles. This follows by the real stationary formula and continuation; it does not require the deformed tables to be in the class. The same exposed-component contradiction proves the bound. Increasing a list and reducing the tolerance can only strengthen these assertions, so both hold simultaneously. $`\square`$

### 5. Fitting all the probes to one trajectory

We first treat Theorem 1. The approximation input is **Mergelyan's theorem** in its usual plane version (see e.g. [Andersson, §1.2, Theorem 3](https://arxiv.org/pdf/1010.0850#page=2)): on a compact set with connected complement, a continuous function holomorphic in its interior is uniformly approximable by polynomials.

Approximate the intended command g by a real polynomial vector G in $`C^k`$ with the required jet. For example approximate the kth derivative uniformly by polynomials, adjust their constant terms for exact agreement there at zero, and integrate k times with the assigned initial values. Take the approximation close enough to stay well within the small ball of positions at which all tables have the regular chart at small fixtures.

Make one branch for each calibration and for each of the disks of Lemma 3. Here are the details of the construction in the complex **time** plane.

* Use a thin closed rectangle containing $`[-1,1]`$ in its interior, so on this rectangle G and r remain in the starting range. Attach separate upward vertical intervals at distinct points of the upper side, and a small closed disk to the end of each interval, touching it at its lowest point. Choose these additions disjoint from each other and otherwise disjoint from the rectangle. Make the reflected additions below the real line.
* For a remote branch work in a tiny neighborhood of time 0. For a calibration branch work near time 0 or $`t_*`$ according to its fixture. The prescribed analytic r thus stays uniformly close to the desired fixture on each attachment. Indeed all tolerances concern finitely many paths and disks; one first chooses the neighborhoods and then takes the rectangle sufficiently thin. The existence of arbitrarily many disjoint attachments only requires their number to be finite.
* Prescribe the position G on the rectangle. On each terminal disk prescribe the required map after affine rescaling, or the constant calibration position. On the joining interval prescribe a continuous route from the value of G at its foot to the map at the contact point. For a calibration this can be done inside the small position ball. For a remote disk go first to zero in this ball, then along its chosen route from §2, finishing at the contact point by a path on the disk. Use conjugate values below the real line.

The resulting compact set has connected complement. Each protrusion consists just of a disk with a stem attached at one end, so a path in the complement of the rectangle can be detoured around the finitely many protrusions. The position prescription U is continuous, holomorphic on the interior. Apply Mergelyan componentwise to

```math
                            (U(t)-G(t))/t^{k+1},
```

set to zero on the rectangle. Replace the approximants by their averages with their reflected conjugates, then multiply by $`t^{k+1}`$ and add G. The resulting u has real coefficients, the required jet, and by Cauchy's estimates on the real interval the required $`C^k`$ proximity, since the rectangle is now fixed.

Use sufficiently small approximation error for the tolerances in §§2–4. Thus the germ of the actual response continues along every calibration branch for the whole class; the same is true on each remote branch for the corresponding closed patch. On its full terminal disk the continued response equals the value of the prescribed chart at the perturbed map $`(u(t),r(t))`$. Indeed one can first use the successive overlapping charts along the stem, including a neighborhood of its junction with the disk; the disk itself lies in the available terminal charts. All these assertions hold on slightly open neighborhoods after u is fixed. They require no matching of unrelated continuations across distant branches.

For a pair we only use branches available to both tables. The number of branches is finite and there are uniform bounds and fixed positive neighborhood radii along them: use the finite chart chains, closed patches and compactness, decreasing the radii for continuity of the now fixed commands. Likewise each variation at one table continues, by the last part of Lemma 3. The construction uses strict margins, so small uniform changes of u on a complex neighborhood of the construction set preserve the conclusions, subject to any imposed real command conditions.

### 6. Continuation from real readings

An analytic response difference or first variation vanishing at the specified infinite sequence vanishes on the real interval, and by continuation at all the required probes. Lemma 3 then gives the two uniqueness statements.

For the uniform finite-sample estimate choose a center in the given real subinterval and a sufficiently small radius a there, so that the segment of radius a belongs to the subinterval and the closed complex disk of radius $`10a`$ lies in a common analytic chart. For integer L measure at the L Chebyshev roots scaled to that segment. If the absolute differences at those points are bounded by $`\delta`$, on the complex disk of radius $`2a`$ the difference of the two responses is bounded by

```math
                         C\big(6^L\delta+(3/8)^L\big).             \tag{12}
```

Indeed on scaling to unit radius the monic nodal polynomial has derivative of absolute value at least $`L2^{1-L}`$ at each root. Each numerator product in the fundamental interpolation polynomials is bounded by $`3^{L-1}`$. For the contour remainder use radius 9, with numerator factors at most 3 and denominator factors at least 8.

Use all dyadic L up to $`N/2`$ and complete to N arbitrary distinct times. For small error choose a dyadic L comparable to a sufficiently small constant times $`\min(N,\log(1/\delta))`$, using the largest available scale for zero error. The choices of **times** do not depend on the error. This gives a bound of the form (3) on the disk; bounded N or large error need only the uniform bound.

This estimate propagates, with positive powers and fixed constants, along the real interval and each required branch to the entire terminal disk. To see this, use small disks of a common radius with the disks of four times that radius still in the consecutive analytic charts. A bound on the smaller disk gives a bound by a constant times its square root on twice the disk, by the three-circle theorem and the uniform outer bound. A finite chain with centers advancing by at most the small radius suffices; take finitely many such chains to cover each terminal disk. In changing charts use their common branches at the junctions. The maximum number of steps over the required chains is fixed. Thus b in (9) obeys the same form of bound with adjusted constants; (9) gives (3).

### 7. Changing one support

For sharpness take any admissible reference triple and perturb only $`h_2`$, remaining normalized if required. Allow small real-valued perturbations holomorphic and bounded by a sufficiently small constant in a wider strip than the one used to define compactness. Take their closure on the smaller closed strip. This gives a compact class by normal families, and all its tables are admissible by the strict margins and Cauchy estimates. One can start with separated disks about the vertices of a nondegenerate triangle, with radii small enough. The commands are kept within the available real range.

For a nonnegative support increment v of this body, the original length at any time can decrease by at most $`2v(b)`$, where b is the angle of the old outer normal at Q expressed in the original body frame. In fact the body has enlarged, and the supporting affine functional of the convex length sum (4) at its old minimizer bounds the possible improvement. At Q its gradient has norm one and points opposite the outer normal; the other terms still satisfy their old supporting inequalities. The factor two comes from doubling.

Run any deterministic adaptive choice of N real measurements on the reference table with exact answers. For the resulting old normal angles $`b_j`$ take

```math
               v(a)=c_0\prod_{j=1}^N\frac{1-\cos(a-b_j)}{D},
```

with fixed D large enough for the wider strip and $`c_0>0`$ small. It preserves all the answers and hence the whole transcript. Its real maximum is at least $`c e^{-CN}`$, by integrating the logarithm of the product, since the mean of $`\log(1-\cos a)`$ is $`-\log 2`$. For an absolute error obstruction instead take $`v=c_1 e^{-H}`$ with $`c_1>0`$ small, keeping the exact reference answers as the common noisy transcript. These give the two required lower bounds, independent of the detailed choice of the trajectory. This completes Theorem 1. $`\square`$

### 8. Prescribing the speed as well

We prove Theorem 2. There are two constraints on the construction. On the complex stems we can now prescribe only heading, not both coordinates. And **on a disk** the integrated holomorphic command must satisfy the speed equation. We therefore change the disks before making the calibration list.

Write

```math
                   u_+=u_1+i u_2,\qquad u_-=u_1-i u_2
```

as independent complex coordinates. Use affine disks parallel to the isotropic direction with $`du_-=0`$. Indeed in Lemma 2, at each exposure the designated argument has nonzero derivative in this direction. In ordinary vector coordinates its gradient is

```math
                       \tau n'(a)+O(\tau^2).
```

This follows from $`da=\tau n'(a)\cdot du,\ d\tau=-\tau^2 n(a)\cdot du`$ and the analytic displacement $`O(\tau)`$ in (7). The leading vector pairs nontrivially with $`(1,-i)`$, since $`-\sin a-i\cos a\ne0`$. Take $`|\tau|`$ small enough. In the last paragraph of the proof of Lemma 2 we can therefore use sufficiently small disks

```math
          u_+=U_++Bz,\qquad u_-=U_-,\qquad |z|\le1,                 \tag{13}
```

where U is the exposing position and $`B\ne0`$. The same covering argument applies. The disk maps and tolerated errors, the continuation routes to their rims and the calibration list of Lemma 3 are fixed for these choices. A route to a rim may finish by moving along the small affine disk from its center. Calibration disks have $`B=0`$.

The intended smooth unit direction $`g'/s`$ has a smooth real angle lift on the interval (one may integrate its signed angular derivative). Approximate this lift in $`C^{k-1}`$ by a real polynomial G preserving its jet through $`k-1`$ at zero, as in §5. On a thin rectangle about the interval use this G as heading, hence the initial complex position

```math
                            \int_0^t s(v)n(G(v))\,dv .
```

It stays well inside the starting chart. Make attachments as before. We may keep s bounded and bounded away from zero on the whole construction set. On a terminal disk of radius $`\epsilon`$ and center $`t_c`$ use $`z=(t-t_c)/\epsilon`$. For (13) with $`B\ne0`$, prescribe a **constant complex heading** $`\gamma`$ there with

```math
                         e^{i\gamma}=\frac{B}{\epsilon s(t_c)} .
```

With $`du_\pm/dt=s(t)e^{\pm i\gamma}`$, the increments from the rim point in the plus coordinate approximate the desired affine increments with uniform error $`O(\epsilon)`$, and in the minus coordinate have size $`O(\epsilon^2)`$. The constants can depend on the finite disk list. For calibration disks prescribe heading zero, giving both increments $`O(\epsilon)`$. Choose the disk sizes sufficiently small.

We now prescribe a continuous complex heading on a stem with these endpoint headings so that the **integrated** command follows its assigned continuous route within any prescribed tolerance, including at its endpoint. Here is an elementary control argument. Parametrize the stem by $`t=t_0+i y`$; the two derivatives in y are

```math
                         b(y)\big(e^{i\gamma},e^{-i\gamma}\big),
                      \qquad b(y)=i s(t_0+i y).
```

Subdivide until each desired subarc has small oscillation. On each subinterval let $`A\in\mathbb C^2`$ be its desired increment in the two coordinates, divided by the subinterval length, and let $`b_0`$ be the coefficient at its left endpoint. For sufficiently large R the convex hull of

```math
 \left\{(w,w^{-1}):
       w\in\{1,-1,i,-i\}\cdot\{R,1/R\}\right\}
```

contains $`A/b_0`$, with convexity over the reals. Indeed after dividing by R these eight vectors approach the signed real coordinate basis in four dimensions. Use their headings successively for the corresponding fractions of time. For constant $`b_0`$ they give exactly the desired increment. To control excursions and errors for varying b, repeat the same construction on increasingly many equal cycles within the subinterval, using $`A/b(y)`$ at the start of **each cycle**. R can be fixed over the finite subdivision and all cycles by nonvanishing of b. The total error from varying b tends to zero by uniform continuity; the oscillation within any cycle tends to zero since the speeds are bounded for this fixed R. Thus the command uniformly approximates the polygonal interpolant. Finally join the finitely many successive headings continuously on short pieces, including the two required endpoint values; the resulting integral change can be made arbitrarily small. This proves the assertion. No bound on the imaginary headings along this construction is claimed.

Prescribe reflected conjugate headings on the lower attachments. Apply the approximation in §5, now to the difference of the heading prescription and G divided by $`t^k`$, zero on the rectangle. We obtain a real polynomial $`\Theta`$ with the required jet. Integrate (3a) on a simply connected open neighborhood consisting of a thickening of the rectangle and its attachments within the analytic domains of the prescribed functions. Uniform approximation of heading on the construction set gives uniform approximation of the integrated paths there: the headings are now bounded, and the integration paths inside the set can be taken of uniformly bounded length. Cauchy estimates on the rectangle also give the required real $`C^k`$ control on u.

Thus the perturbed terminal maps meet the tolerances of Lemma 3, with the prescribed fixture functions unchanged. The continuation and estimates of §§5–7 finish Theorem 2. $`\square`$

In particular the speed condition does not require a relation between the translation and rotation clocks. The construction does not show that an unmodified straight line, a circle, or an arbitrary given trajectory has the separation property. It also does not infer uniqueness of the table from (2) at a single static configuration.
