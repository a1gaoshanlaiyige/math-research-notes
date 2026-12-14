# At most two local dynamics from sparse billiard lengths
## A sharp twofold ambiguity, its infinitesimal alternative and finite measurements in analytic families

*Research draft. Proposed proof; not externally reviewed or formalized. No priority claim.*

> **导读**　平面三障碍台球，一座障碍都不用事先知道。每次测一条两度经过 3 号的周期光路，两个间隔都趋于无穷而且彼此不等。可以把数据抽得任意稀。假定参考表的两周期回归不是纯线性正规型，所得数据至多容许**两种**不同的局部动力学。不是至多两张几何桌子。
>
> 尖点在于两种不确定性不能同时发生。真有两种答案时，每个答案的线性化都没有盲区。有线性化盲区时，答案本身反而唯一；盲区只有一维，而且二阶必能看出变化。这两种情形都能让一座真实的解析障碍实现。
>
> 证明把离散的样本列变成四维空间中的一张公共曲面。在曲面上，每个候选答案都有一个方向使自己的二阶型为零。两个不同答案的方向一定不同；第三个答案若存在，就会把其中两个半定二阶型作严格凸组合，却又不能丢掉零方向。
>
> 还有一个有限测量推论。给定解析参数族，任意稀的样本尾部都有有限个周长能局部识别参考动力学，误差至多损失一次开平方。若参数本身给出一阶独立的变化，参数有几个就只需几个周长。

### 1. Results

For a planar exterior billiard with three disjoint compact convex obstacles, real analytic boundaries of positive curvature, and no line meeting all three, use the double marks of [Osterman, author version, pp. 3–4](https://arxiv.org/pdf/2208.12244):

```math
   w_m=3(12)^{m-1}1,\qquad l_{m,n}=L(w_m w_n),\qquad
               m<n,\quad m\longrightarrow\infty .                    \tag{1}
```

Here L denotes the perimeter for a cyclic word, counting repetitions in full. Fix **any** infinite list as in (1). A sequence indexed by the list is called negligible if it is eventually smaller in absolute value than $`e^{-Bn}`$ for every fixed $`B>0`$. Two tables give the same observations if the difference of the listed lengths is negligible. Exact equality is more than sufficient.

The compact set of interest on the collision section consists of the homoclinic orbit $`(21)^\infty 3(12)^\infty`$ and its limiting two-cycle. A **matching** is an analytic conjugacy H near these compact sets carrying coded points to corresponding points with the same labels and times, with an analytic u such that

```math
         H^*\widetilde\alpha-\alpha=du,\qquad
                    \widetilde\tau\circ H-\tau=u\circ F-u .           \tag{2}
```

Here F is the collision map, $`\tau`$ is the next flight length and $`\alpha`$ is tangential velocity times the differential of arclength. Identities hold locally along the compact set, shrinking neighborhoods for compositions.

We count local dynamics up to this matching. Equivalently we count the different normalized data

```math
                    \mathcal D=(L_*,C,\lambda,A,\Omega,P)            \tag{3}
```

of §2, consisting of four scalars, a one-variable germ and a symmetric two-variable germ. In particular infinitesimal questions here concern the variations of (3), **not** boundary motions that leave all these data unchanged to first order. Call the base nonlinear if the exponent of the area normal form of the two-cycle is nonconstant, i.e. $`\Omega\not\equiv0`$.

**Theorem 1.** Suppose the observations come from at least one table with nonlinear base.

* There are at most **two** matching classes giving those observations.
* At any candidate consider the real vector space of infinitesimal changes of (3) for which the first variations of the observed lengths are negligible. This space has dimension at most **one**. If there are two classes the space is **zero** at both.
* Both alternatives, two classes and a singleton with a one-dimensional kernel, occur at every nonlinear reference table for suitable lists (1). In both constructions it suffices to allow a change in just one of obstacles 1 and 2.

In the upper bound one may even allow arbitrary real analytic germ variations in (3) of the indicated symmetry and orders of vanishing, without imposing geometric realizability. The derivative of a length is then taken by the formula in §2 for sufficiently large indices.

**Theorem 2.** Let a real analytic arc of data (3) start at a nonlinear base. Suppose its first nonzero change is of order r in the parameter $`\epsilon`$, $`1\le r<\infty`$, meaning the least order of change among all the scalars and all Taylor coefficients of the germs. There exist $`B>0`$ and $`m_0`$, depending on the arc, such that

```math
      \max_{r\le i\le 2r}\big|[\epsilon^i]l_{m,n}\big|
                         \ \ge\ e^{-Bn}\qquad(n>m\ge m_0).           \tag{4}
```

Here arcs of germs are jointly analytic on common neighborhoods, and the assertion includes arcs of tables. The factor two in the upper index is sharp. In particular a nonzero invisible first variation cannot be extended even to second order on the same list.

**Theorem 3.** Consider any jointly real analytic finite-parameter family of tables $`\mathcal B_\theta`$ near a nonlinear reference $`\mathcal B_0`$. In every tail of (1) there is a finite sublist J and constants $`C_0,\delta>0`$ such that, locally at zero,

```math
       \|\mathcal D(\theta)-\mathcal D(0)\|_\delta
               \le C_0\left(\max_{(m,n)\in J}
                         |l_{m,n}(\theta)-l_{m,n}(0)|\right)^{1/2}.   \tag{5}
```

The norm uses the absolute values of the scalars and the sup norms of the germs on closed complex disks and bidisks of radius $`\delta`$. When the infinitesimal kernel in Theorem 1 at the reference is zero, the exponent can be replaced by one.

If the differential of $`\theta\mapsto\mathcal D(\theta)`$ is injective on a p-dimensional parameter space, $`p\ge1`$, p marks suffice in (5), also with $`\|\theta\|`$ on the left. The resulting finite map can be taken to be locally invertible with analytic inverse, or, in analytic source and target coordinates, of the form

```math
                     (\xi,s)\longmapsto(\xi,s^2),
                          \qquad \xi\in\mathbb R^{p-1}.               \tag{6}
```

In particular equality to the reference identifies its parameter locally. The square root cannot generally be removed, even for one parameter.

The estimates are relative to a given reference, not an inverse Lipschitz estimate between arbitrary pairs. There is no claim here of geometric rigidity from (3), of identification from finitely many measurements in the unrestricted analytic class, or of uniform conditioning as the list varies.

### 2. The four external variables

We use [R, *One ray of lengths at a billiard homoclinic orbit*](one-ray-of-lengths-at-a-billiard-homoclinic-orbit.md), §§2–5, and [E, *Exact coincidences at the logarithmic offset of an open billiard*](exact-coincidences-at-the-logarithmic-offset-of-an-open-billiard.md), §§2–5. We describe the needed inputs to specify exactly what is being counted.

On obstacle 1 use canonical local coordinates with reversal equal to swap, in which the two-step return is

```math
        (X,Y)\mapsto(X e^{-\phi(I)},Y e^{\phi(I)}),\quad I=XY,
 \qquad \lambda=\phi(0)>0,\quad \mu=e^{-\lambda},\quad
        \Omega(I)=\int_0^I(\phi(t)-\lambda)\,dt .
```

With 3 at time zero, cut at $`-b_0,b_0`$ for a sufficiently large odd $`b_0`$. The excursion graph in product coordinates is

```math
 (I/Y,Y)\mapsto(X',J/X'),\qquad
             2\log Y=\log A+P_I,\quad 2\log X'=\log A+P_J .
```

The sign of the chart is chosen to make $`Y,X'`$ positive here; both are $`\sqrt A`$ at $`I=J=0`$. The function P is symmetric and both germs in (3) vanish through first degree. The length $`L_*`$ is the two-cycle length and C the corrected excursion length at zero as in [E, §2]. Lengthening the cut changes the data by the invertible transformation [E, (8)]. A common cut can be used for any finite comparison or a small family. The data are analytic in analytic families on smaller fixed disks by [E, §3]: the chart construction there uses analyticity of finite flight maps and applies just as well with all three obstacles varying.

Put $`k=m-b_0,\ l=n-b_0`$. Regard

```math
              U=(\alpha_1,\alpha_2,k,l)
```

as **four independent real variables**. Their physical values are $`\alpha_1=-\lambda k,\ \alpha_2=-\lambda l`$. Write $`t=e^{\alpha_1},\ t'=e^{\alpha_2}`$. For the positive small solution of the critical equations put

```math
 \begin{aligned}
  \mathcal F(U)&=\operatorname{stat}_{x,y}
  \left\{x(\log(x/A)-\alpha_1-1)+y(\log(y/A)-\alpha_2-1)
                     +k\Omega(x)+l\Omega(y)-P(x,y)\right\},\\
        x&=At\, e^{P_x-k\Omega'(x)},\qquad
        y=At'\, e^{P_y-l\Omega'(y)} .                                \tag{7}
 \end{aligned}
```

By [R, (7)–(10)],

```math
                l_{m,n}=(k+l)L_*+2C+\mathcal F(U)                    \tag{8}
```

at the physical arguments, for all sufficiently large $`m,n`$. The scaled $`x/(At),y/(At')`$ are analytic in $`t,t',kt,lt'`$ at zero and begin with one. Substituting the critical equations removes the logs from the critical value. At physical arguments with $`l>k`$ its first term is $`-A(t+t')`$ with error $`O(k t^2)`$, since $`lt'\le kt`$ for k large. The same analytic equations apply under small changes of germs. These facts follow directly from (7) and analytic implicit solution.

By [R, §5] equal data give a matching and a matching gives equality of all sufficiently long double marks, independently in the two indices. Equality of the latter identifies the data by [R, §3] on just an irrational ray. This proves the equivalence used in §1. To bound the number of classes it suffices to consider triples, so there is no issue about finding a uniform cut over all candidates.

Comparing two tables with equal observations along (1) first identifies $`L_*,C,\mu,A`$ as in [R, §2], by division, subtraction, k-th roots and the common factor $`t+t'`$. In the infinitesimal problem the corresponding four variations vanish. In detail, if the length variation is negligible, its leading decomposition is

```math
    (k+l)\dot L_*+2\dot C+
          A(kt+lt')\dot\lambda-(t+t')\dot A+O(k^2t^2).
```

This follows by stationarity or the scaled equations, and the four terms are read in the displayed order. The same argument applies successively to each coefficient along an arc whose length coefficients are negligible through a given order. After the earlier scalar changes vanish, all remaining contributions of earlier **germ** changes to this order are $`O_i((1+k)^{C_i}t^2)`$, by analyticity in the scaled arguments or (7). Indeed at fixed scalars the changes start with the quadratic germs, and variation of x and y carries the outer factors $`t,t'`$. The estimates also hold for $`l/k\to\infty`$, using $`l^a e^{-\lambda l}\le k^a e^{-\lambda k}`$ for k large at each fixed a.

With scalars fixed the differential at the data of one table is

```math
             G(U)=k B(x)+l B(y)-Q(x,y),\qquad
             B=\dot\Omega,\quad Q=\dot P.                           \tag{9}
```

For a finite comparison, $`\mathcal F_1-\mathcal F_0`$ is the integral of (9) in a linear interpolation of the two germs with $`B=\Delta\Omega,\ Q=\Delta P`$. Throughout, a nontrivial comparison or variation means $`(B,Q)\ne(0,0)`$.

### 3. The only exceptional scale

A finite number of negligibility statements on (1) can always be restricted together to a single subsequence with $`l/k\to c\in[1,\infty]`$. If a nontrivial comparison involving a nonlinear base or a nontrivial invisible variation at a nonlinear base occurs, pass to a further subsequence as follows.

**Lemma 4.** We must have

```math
 c=a/b>1,\quad (a,b)=1,\quad
 r_0=ck-l\longrightarrow+\infty,\qquad z=\mu^{-r_0}.                 \tag{10}
```

Use the subscript on $`r_0`$ to distinguish the drift from an order r of deformation. For **every** nontrivial negligible comparison and every nontrivial invisible variation on this subsequence with the common scalar data, let q be the order of B and p the least weight $`i+cd`$ in Q. Then

```math
 \begin{gathered}
   p=q<\infty,\quad
   j=\max\{d:i+cd=q,\ Q_{id}\ne0\}>0,\quad b\mid j,\\
   q\ge (1+c)j,\qquad k\asymp z^j .                                 \tag{11}
 \end{gathered}
```

The integer j is consequently the same for all of them. For this last conclusion the remaining comparisons and variations do not require nonlinearity.

**Proof.** For comparisons this follows from [R, §§3–4] and [E, §5]; we review the argument including the derivative case. Orders and least weights for a zero germ are infinite. If $`c=\infty`$, first compare B and $`Q(x,0)`$ by order; in case of a tie B dominates by k. If both are zero factor the lowest power of y out of Q, then take the first x term at that y degree. These give a single nonzero leading term of magnitude at least $`e^{-Cn}`$, since $`t'`$ is smaller than any fixed power of t and all comparisons use only fixed degrees.

At a finite c unequal weights are exponentially separated. One may truncate above any fixed total degree larger than the first weight being compared since $`x,y=O(t)`$. At irrational c the weight p has only one term, and $`p=q`$ requires a pure x term that loses to k. At rational c pass to a further subsequence with the offset $`l-ck`$ fixed or diverging with fixed sign. For a diverging offset the least d at weight p wins for a positive offset, the largest d for a negative offset, by the factor $`\mu^{d(l-ck)}`$. The B terms together start with $`k B_q A^q t^q`$ when present; even for $`c=1`$ the positive diverging offset kills the y contribution. Thus only (10) and a balance between k and $`z^j`$ at $`p=q`$ can give negligibility. Symmetry forces $`i\ge d`$ at a least weight when $`c>1`$, proving (11). All these leading terms are uniform under interpolation.

For completeness, on a line $`l=ck+\delta`$ with $`c=a/b\ge1`$ rational, the nonlinear comparison case is [R, §4]. For a variation write $`T=t^{1/b},\ t'=D_0 t^c,\ D_0=\mu^\delta`$; thus $`D_0<1`$ for $`c=1`$. Formula (9) has a T expansion with polynomial coefficients in k by (7). All coefficients must vanish since any first nonzero coefficient would give a power of T times a nonzero polynomial, with smaller remainder. A direct tail estimate follows by Taylor expansion in $`T,kT^b`$ to any fixed larger order, allowing an extra factor $`1+k`$.

Let $`g+1`$ be the order of $`\Omega`$, with coefficient $`\omega\ne0`$. Re-expand with an additional variable $`\sigma=k t^g`$ near zero. The solutions for $`x/t,y/t^c`$ are analytic in $`T,\sigma`$, since the exponents contain k and l only multiplied by at least $`t^g`$. The differential (9) is meromorphic with at most a fixed finite T pole. Its expansion still has all coefficients zero, because substitution of $`k t^g`$ for $`\sigma`$ is injective on exponent pairs and gives the previous expansion for bounded k. At $`T=0`$ the limiting scaled solutions $`X,Y`$ satisfy

```math
 \log(X/A)=-(g+1)\omega\sigma X^g,\qquad
 \log(Y/(A D_0))=-\mathbf 1_{c=1}(g+1)\omega\sigma Y^g .
```

At weight $`d_0=\min(p,q-g)`$ we get

```math
       -Q_{[d_0]}(X,Y)
       +\sigma B_q(X^q+\mathbf 1_{c=1}Y^q)=0,                        \tag{12}
```

where brackets retain the indicated weight and an absent term is omitted. For $`c>1`$, Y is a nonzero constant and X varies. Different monomials in the first term give different powers of X, while the second when present has a nonzero log factor multiplying $`X^{d_0}`$, impossible. For $`c=1`$ the ratio $`v=Y/X`$ varies near $`D_0`$. Divide by $`X^{d_0}`$. The second term when present is

```math
  \frac{B_q}{(g+1)\omega}
           \frac{1+v^q}{1-v^g}\log(v/D_0),
```

which cannot be a polynomial, by continuation toward zero. Without this term the first polynomial alone contradicts the choice of $`d_0`$. This finishes the proof. $`\square`$

### 4. From one sequence to a common hypersurface

Assume (10)–(11). Fix a nontrivial negligible difference $`\mathcal H=\mathcal F_1-\mathcal F_0`$ or a nontrivial invisible differential $`\mathcal H=G`$. Set

```math
 t=T^b,\qquad t'=T^a z,\qquad l=ck-r_0 .
```

First allow $`T,k,z,r_0`$ to be independent. The stationary equations, followed by (9) or its integral, give

```math
 \begin{aligned}
   \frac{\mathcal H}{A^q B_q T^{bq}}&=k-P_0(z)+
               \sum_{\nu\ge1}T^\nu U_\nu(k,z,r_0),\\
   P_0(z)&=\frac1{A^q B_q}\sum_{i+cd=q} Q_{id} A^{i+d}z^d .         \tag{13}
 \end{aligned}
```

All $`U_\nu`$ are polynomials. The series converges for T small locally uniformly in bounded parameters. On the physical subsequence the tail after order D is $`O(T^{D+1}(1+k)^{C_D})`$ for each fixed D. The same estimate holds when the k in polynomial coefficients is replaced by any fixed polynomial in $`T,z,r_0`$. Indeed $`z,r_0=O(k)`$ by (11); the analytic solutions in $`t,t',kt,lt'`$ can be truncated to a fixed larger order before substitution. These statements apply to the unnormalized expressions as well as their derivatives of fixed order in any auxiliary analytic deformation keeping the scalar data fixed. If the scalars only have zero changes through that order, they can be frozen for this purpose.

Solve (13) equal to zero in k:

```math
        k=\mathcal K(T,z,r_0)=P_0(z)+\sum_{\nu\ge1}T^\nu K_\nu(z,r_0).
                                                                         \tag{14}
```

The implicit solution exists near every bounded patch at $`T=0`$, with polynomial coefficients by the recursion and unit leading derivative. The physical k is approximated by every truncation of (14) to within $`O(T^{D+1}(1+k)^{C'_D})`$ after order D. To see this substitute that truncation into the order D part of (13); by construction the remaining polynomial has only higher T degrees. Subtraction of its value from the physical value gives the difference of the k arguments times $`1+O(T(1+k)^C)`$. This proves the estimate using negligibility and $`n\asymp k`$, with no need to evaluate a convergent implicit solution at unbounded z.

Now take **any** other negligible response J of the indicated expansion type, including a higher coefficient along a deformation as above. After substitution of (14) it vanishes identically. In fact a first nonzero coefficient polynomial in $`z,r_0`$, evaluated on (10), is asymptotic to a nonzero constant times $`z^u r_0^v`$, by first maximizing u then v. The truncation estimates, applied to any sufficiently high fixed order, would make this coefficient times its T power the leading physical term, contradicting negligibility. This reasoning is also valid after shifting by a fixed T power.

In particular, for z in any bounded open positive interval with compact closure there and $`r_0`$ in a bounded interval, we have, for T positive sufficiently small, a regular real analytic hypersurface

```math
 \Sigma:\quad U=\big(b\log T,\ a\log T+\log z,\
                     \mathcal K,\ c\mathcal K-r_0\big).               \tag{15}
```

All the responses under comparison vanish on it. The gradient of each nontrivial comparison or first differential is a nonzero normal there: in direction $`(0,0,1,c)`$ its derivative starts with $`A^q B_q t^q`$ by (13) with its own q and B. The argument applies to any finite collection, by shrinking the patch. Hereafter we use bounded real parameters on such a patch; in particular no positivity of k or l is needed. The stationary x and y are positive.

### 5. Counting the null lines

At a point of (15) let M be the Hessian of the stationary objective in (7) in the internal variables x,y, and write $`e_1,e_2`$ for their coordinate vectors. We have

```math
 \begin{gathered}
 M=\operatorname{diag}(1/x,1/y)+O(1)>0,\qquad
 L=\big(-e_1,\ -e_2,\ \Omega'(x)e_1,\ \Omega'(y)e_2\big),\\
 D_U(x,y)=-M^{-1}L,\quad
 \nabla\mathcal F=(-x,-y,\Omega(x),\Omega(y)),\qquad
 D^2\mathcal F=-L^t M^{-1}L .                                        \tag{16}
 \end{gathered}
```

These are ambient differentials. The null plane of the Hessian has basis

```math
           v=(\Omega'(x),0,1,0),\qquad w=(0,\Omega'(y),0,1).           \tag{17}
```

On the affine plane through U in these directions the stationary point stays fixed locally: both critical equations are unchanged at the same x,y. Thus $`\mathcal F`$ and any first differential (9) are affine on this plane.

**Lemma 5.** For two distinct candidates, numbered 0 and 1, with common observations on the exceptional subsequence, the Hessians in (16), restricted as quadratic forms to $`T_U\Sigma`$, are negative semidefinite of rank two and have **different** null lines, after choosing a generic fixed positive z and T sufficiently small.

**Proof.** Use q, B and Q for this pair. Subtraction of the critical equations gives, with indices indicating the candidate,

```math
 \begin{aligned}
  x_1-x_0&=O(t^q),\\
  y_1-y_0&=D(z)t^q+o(t^q),\qquad
     D(z)=\sum_{i+cd=q}d\,Q_{id}A^{i+d}z^d\ne0.                      \tag{18}
 \end{aligned}
```

As in [E, (22)], the direct changes in the two right sides of (7) are of order at least q, and in the second the contribution of order q is $`yQ_y`$, as $`cq>q`$. The Jacobian in x,y of the right sides has rows $`O(t),O(t^c)`$ along the segment between solutions, so the inverse correction does not affect (18). In particular the normal $`d(\mathcal F_1-\mathcal F_0)`$ applied to either $`v_0`$ or $`v_1`$ starts with $`B_q A^q t^q`$: from

```math
       \Omega_1(x_1)-\Omega_0(x_0)-\Omega_i'(x_i)(x_1-x_0)
```

subtract the direct change at the opposite endpoint, leaving only a quadratic Taylor error. Both planes (17) are transverse to the tangent hyperplane, proving the rank assertion.

In fact the two ambient null planes have trivial intersection. The first slopes differ by a quantity starting with $`qB_q (At)^{q-1}`$, since (18) gives an error only of order q from displacement. For the other slopes the direct change starts with

```math
                  qB_q(Az)^{q-1}t^{c(q-1)} .
```

Unless there is a common nonzero coefficient of $`\Omega_i`$ at some degree $`g<q`$, displacement enters later since $`q>c`$. Otherwise take the first such degree $`g\ge2`$. The displacement term starts with

```math
             g(g-1)\Omega_{0,g}(Az)^{g-2} D(z)t^{q+c(g-2)} .
```

If the weights coincide, $`q-g+1=q/c>j`$ by (11), so the displayed coefficient has z-degree at most $`g-2+j<q-1`$. Cancellation as a polynomial is impossible. Avoiding finitely many positive z in these tests proves the assertion for the pair, and likewise simultaneously for any finite collection. The claim about the lines follows. $`\square`$

Suppose now that three distinct classes give the same observations. We can include the nonlinear reference as one of the three. By Lemma 4 applied to a pair with that reference, and then the other pairs, we reach (10)–(11). All differences vanish on the same (15). By §4 the three gradients in (16) are collinear and pairwise distinct. At the chosen point one of them is a strict convex combination of the other two. The **same combination** holds for the Hessians restricted to the tangent hyperplane. Indeed use the fixed coefficients at this point and differentiate the corresponding equality of values twice along any curve in $`\Sigma`$; the gradient relation eliminates its acceleration. But a strict convex combination of the two outer forms is negative definite on the hyperplane by Lemma 5. This contradicts rank two of the middle one.

Suppose there are two classes and an invisible nontrivial variation at either, say 0. Once again we have (15), and $`dG`$ is a nonzero multiple of $`d(\mathcal F_1-\mathcal F_0)`$. The same proportionality holds for the restricted Hessians. On the null line of table 0, the left form vanishes by affinity on (17), while the right one is nonzero by Lemma 5. This is impossible, whether or not table 0 itself is nonlinear.

Finally, for one class based at the nonlinear reference consider two nontrivial invisible variations $`G_1,G_2`$ with corresponding $`B_i,Q_i`$. Equations (9) and (17) give $`dG_i(v)=B_i(x),\ dG_i(w)=B_i(y)`$. The normals are proportional so

```math
                      B_1(x)B_2(y)=B_2(x)B_1(y).                     \tag{19}
```

The map $`\Sigma\to(x,y)`$ is a submersion: in (16) the ambient differential has rank two, and its kernel contains v transverse to $`\Sigma`$, since $`B_1(x)\ne0`$. Thus (19) holds on an open set and forces proportional germs. Equation (9) then gives the same proportionality for the $`Q_i`$. This proves the bounds in Theorem 1.

### 6. A nonzero differential costs a second variation

If (4) fails there is a sequence (1) on which all the indicated coefficients are negligible, by taking successively larger m and B. The lower coefficients vanish by assumption, and all scalar changes vanish through order $`2r`$ by §2. Denote by $`(B,Q)`$ the changes in the germs at order r, and by $`(B_2,Q_2)`$ their changes at order $`2r`$, without factorials beyond those in Taylor coefficients.

The response at order r is (9), with $`(B,Q)\ne(0,0)`$. At order $`2r`$ it is

```math
 \begin{split}
 J(U)&=k B_2(x)+l B_2(y)-Q_2(x,y)-\tfrac12 d^t M^{-1}d,\\
 d&=\big(kB'(x)-Q_x(x,y),\ lB'(y)-Q_y(x,y)\big)^t .                  \tag{20}
 \end{split}
```

Indeed the internal first displacement at order r is $`-M^{-1}d`$; intermediate changes of the germs enter no quadratic product at order $`2r`$. Here $`M^{-1}`$ is analytic in the scaled variables by factoring out the diagonal $`1/x,1/y`$ in the stationary Hessian, so the use of the expansions of §4 is legitimate also directly in (20).

By Lemma 4 and §4 we have a regular $`\Sigma`$ on which both G and J are zero, with $`d_U G\ne0`$. Take the tangent vector

```math
                             V=B(y)v-B(x)w .
```

The straight line in this direction keeps x,y fixed by (17), so $`D^2G[V,V]=0`$. Since $`d_U J`$ is a multiple of $`d_U G`$ (possibly zero), differentiating along a curve in $`\Sigma`$ gives $`D^2J[V,V]=0`$ as well.

On the straight line both M and d are affine, and the second derivative of $`\tfrac12 d^t M^{-1}d`$ there is

```math
                   (d'-M'M^{-1}d)^t M^{-1}(d'-M'M^{-1}d),            \tag{21}
```

where the primes on the line quantities are directional derivatives. The first component of the vector in parentheses is

```math
                   B(y)\big(B'(x)-\Omega''(x)(M^{-1}d)_1\big).
```

This is nonzero: $`d_1=O(t^{q-1})`$, $`d_2=O(t^{q-c})`$ by (11), while $`(M^{-1})_{11}=O(t)`$ and $`(M^{-1})_{12}=O(t^{1+c})`$ by (16). Thus $`(M^{-1}d)_1=O(t^q)`$, smaller than the leading $`qB_q(At)^{q-1}`$ in $`B'(x)`$. Also $`B(y)\ne0`$. The remaining terms of J in (20) are affine on this line. Positivity in (21) gives the contradiction $`D^2J[V,V]<0`$, proving Theorem 2. $`\square`$

### 7. Finite measurements without an immersion assumption

For the family in Theorem 3 write $`h_{m,n}(\theta)`$ for the measured lengths minus their reference values. Fix any tail in (1), discarding a further finite part to use (7) uniformly in a neighborhood if needed. These are real analytic germs. The ideal they generate in the real analytic local ring has generators $`h_1,\ldots,h_N`$ from the list. Here we only use ordinary Noetherianity: for a nonzero ideal make one element regular in the last variable by a linear change, use Weierstrass division, and generate the remaining module of remainders in a finite free module over the ring with one fewer variable by induction. A finite generating set involves only finitely many original elements. We may add a mark if the ideal is zero.

Let $`D(\theta)`$ be the sum of squares of the four scalar changes together with the sum of the squares of all real Taylor coefficient changes of the two germs weighted by $`R^{2d}`$ at total degree d. For small R this is analytic by normal convergence also on a complex parameter neighborhood, using the jointly analytic data on a larger disk and bidisk. For real parameters

```math
                     \|\mathcal D(\theta)-\mathcal D(0)\|_\delta^2
                                  \le C D(\theta)\qquad (0<\delta<R)
```

by Cauchy–Schwarz. On any real analytic arc through the reference along which D does not vanish identically, its order is $`2r`$ with r as in Theorem 2. That theorem gives a mark in the tail of order at most $`2r`$ on the arc. Hence at least one of the finite generators has order at most $`2r`$. When the infinitesimal kernel is zero, one has order at most r: the first change of the data cannot be invisible, so a mark with nonzero order-r coefficient exists in every tail.

Consequently

```math
             D\le C \max_i |h_i|,\qquad
 \text{respectively}\qquad D\le C\sum_i h_i^2 .
```

Indeed failure of the first inequality makes $`(0,0)`$ adherent to the semianalytic set

```math
        \{(\theta,u): D(\theta)>0,\ u>0,\ \sum_i h_i(\theta)^2
                                               <u D(\theta)^2\}.
```

Apply real analytic curve selection, for example [Niederman, *Hamiltonian stability and subanalytic geometry*, Theorem 2.5](https://www.numdam.org/article/AIF_2006__56_3_795_0.pdf#page=9). The arc violates the order inequality just proved. For the second inequality replace $`D^2`$ by D in the set. This proves (5) and its Lipschitz improvement.

Under the immersion hypothesis the common differential kernel of the tail of marks has dimension at most one by Theorem 1. In rank p choose p independent marks and apply analytic inversion. Otherwise choose $`p-1`$ independent marks and use their differences as the first coordinates $`\xi`$, completed by a parameter s. On the arc $`\xi=0`$ the normalized data change to first order, but all the observed differentials vanish. Some further mark must have nonzero second derivative along the arc by Theorem 2. For this last output $`h(\xi,s)`$, solve $`h_s=0`$ for $`s=s_0(\xi)`$ and subtract $`h(\xi,s_0(\xi))`$ from the output. The remainder is $`(s-s_0(\xi))^2`$ times an analytic unit. Change the output sign if necessary and absorb the square root of the positive unit into the last parameter, obtaining (6). Both analytic coordinate changes are locally bi-Lipschitz. This proves Theorem 3. $`\square`$

### 8. Both kinds of ambiguity occur on true tables

For the two-class example apply [E, Theorem 1] at the given nonlinear reference and with either of the indicated obstacles variable. The perturbed table has a different exponent germ and exactly the same listed lengths. By Theorem 1 above there is no third class and no infinitesimal kernel at either. In particular neither kind of ambiguity is an artifact of comparing formal solutions of (7).

Here is the other example. We perform the construction **in the tangent space at one fixed table**, keeping exact zero first variations instead of exact lengths. Fix $`a>b`$ coprime, $`c=a/b`$, j a positive multiple of b, and $`q=(1+c)j`$. Use a radial variation f of either first or second boundary from a fixed interior point. Keep its radial value and first derivative zero at the closest site. By [E, Lemma 3] and §2 we can prescribe

```math
   \dot L_*=\dot C=\dot\lambda=\dot A=0,\qquad
           B_{\le q}(x)=x^q,\qquad
           Q_{\le q}(x,y)=\beta A^{q-2j} x^j y^j ,                  \tag{22}
```

where subscripts indicate Taylor polynomials through degree q and $`\beta`$ is a fixed positive number initially. The length $`L_*`$ is automatic from the fixed site. Real trigonometric polynomials suffice. At any later stage, for an arbitrary finite family of marks already having zero first variation, we can add $`\Delta\beta`$ times a trigonometric polynomial direction changing only $`\beta`$ by one unit in (22) and vanishing with first derivative at **all their impact sites** on that obstacle. Those first variations therefore remain zero; all site constraints use the same original table. No bound uniform in the size of this finite set is needed.

Given the current $`\beta_0>0`$, take a large positive integer h, set $`z=\mu^{-h/b}`$, choose k nearest to $`\beta_0 z^j`$ with $`ak\equiv h\bmod b`$, and put $`l=(ak-h)/b`$. In particular $`l>k`$ for large h. For the corresponding mark the response along the just chosen segment of variations is

```math
                 \frac{\dot l_{m,n}}{A^q t^q}=k-\beta z^j+o(1) .      \tag{23}
```

This is (9) with (22) and $`t'=zt^c`$. On a fixed small segment the errors after division are bounded by a constant times

```math
                 k^2t+k z^q t^{(c-1)q}+t,
```

which tends to zero. The values $`(k\pm1)/z^j`$ for $`\beta`$ give opposite signs in (23). Choose a zero between them. The required change in f has arbitrarily small norm on a fixed narrow complex strip if h is large enough, as the new direction was chosen before h.

Repeat with increasing h and k and summably small changes, keeping $`\beta`$ in a fixed compact interval inside the positive half-line. The limit is an analytic radial variation, retains (22) by continuity and annihilates every mark chosen, exactly. Adding $`\epsilon f`$ to the initial radial function gives a family of true tables for small real $`\epsilon`$ by openness of the assumptions. Its normalized differential is nonzero by (22), so its observations at the original table allow exactly one matching class by §5. Its first length variations vanish on the list, and its second variations cannot be negligible, by §6. This proves sharpness of (4); also every finite sublist gives errors $`O(\epsilon^2)`$ while the data change by order $`|\epsilon|`$, so no exponent larger than $`1/2`$ works generally in (5).

For comparison an irrational limiting ratio gives a singleton with zero kernel by §3. The dichotomy concerns data of local dynamics, and the examples make no assertion about the full marked length spectrum. $`\square`$
