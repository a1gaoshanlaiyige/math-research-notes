# Moving any one of three scatterers in a marked-length experiment
## One primitive six-bounce response suffices, whichever label moves

*Research draft. Candidate proof. No claim of external review, formal verification or priority.*

> **导读**　三个障碍物任选一个平移，只量一个六碰周期的周长随平移的变化，能不能确定三座的形状和相对位置？这里要求周期从 Osterman 猜想指定的双指标族中选。这个族并不对称。特别是当第一座移动时，不能直接照搬第三座移动的解法。
>
> 办法是先把最短折线的长度解析延拓到无穷远。这是在纸上做延拓，**不需要真的把障碍物移远**。远处的前两项能测出两个支撑函数导数之差的平方。下一项里既有曲率半径，又有一个取决于开方符号的修正。关键在于前者的第一谐波一定消失，而后者的第一谐波一定不消失，因为分离的两个凸体不可能具有同一个 Steiner 点。这样，连符号也能测出来。
>
> 我们也说明单项的真实周期不能再短。若允许外加三个固定读数，则有另一套取样法，可以把所需的总测量次数压到目标误差倒数的对数级。

### 1. Single-mark rigidity

Let $`D_1,D_2,D_3`$ be pairwise disjoint compact planar convex bodies with nonempty interiors, strictly positive curvature and regular real analytic boundaries. Suppose no line meets all three bodies. Consider the marked lengths

```math
                 \ell_{m,n}=L\big(3(12)^{m-1}1\,3(12)^{n-1}1\big),
                        \qquad m,n\ge1,                              \tag{1}
```

of periodic exterior billiard trajectories, counting repetitions. We treat [Osterman, §6, Conjecture 3](https://www.aimsciences.org/data/article/export-pdf?id=65547932fac71d5c94c38700#page=1) ([author version, pp. 3 and 24](https://arxiv.org/pdf/2208.12244)) for the following submanifolds: all small translations of any one specified scatterer, keeping the other two fixed. That conjecture is phrased for a collection of marks. We need only one. We do not address the arbitrary-submanifold question or recovery at a single fixed configuration.

Write $`L_i(u)`$ for the following measurement when translating the indicated body by $`u\in\mathbb R^2`$, in fixed coordinates:

```math
         L_1=\ell_{1,2},\qquad L_2=\ell_{3,3},\qquad
         L_3=\ell_{1,2}.                                              \tag{2}
```

Only one i is used in a given experiment.

**Theorem 1.** For each i separately, the germ of $`L_i`$ at zero determines the three labelled bodies up to a common translation. Even the first-variation statement holds: in a deformation differentiable in $`C^3`$ with real analytic first variations of the support functions, the kernel of the variation of the response germ consists exactly of common translations. In both statements values alone (respectively their first variations) on the sequence

```math
                 u_j=s_j e_1+\exp(-1/s_j^2)e_2,\qquad
                  s_j>0,\qquad s_j\longrightarrow0                  \tag{3}
```

suffice, for any fixed independent directions $`e_1,e_2`$.

All three chosen marks have **primitive period six**. In the family (1), no single mark of smaller primitive period suffices, even with the entire response on a small disk.

For i equal to 3 this is the uniqueness and variation result in [R], *A six-bounce response determines three analytic scatterers*, Theorems 1–2. Interchanging labels 2 and 3 in the primitive word $`1\,3\,1\,2\,1\,3`$ gives $`1\,2\,1\,3\,1\,2`$, which, rotated, is $`3\,1\,2\,1\,2\,1`$. This word twice is exactly the word of $`\ell_{3,3}`$. This proves the assertion for i equal to 2. But interchanging 1 and 3 would not do: the primitive word would contain three occurrences of 3, impossible in (1). Sections 2–5 give a separate proof for i equal to 1, independent of [R].

The minimality statement is elementary. A word in (1) either is primitive or consists of two equal blocks, by the two occurrences of 3. In the latter case $`m=n`$, and the primitive length is $`2m`$. The shorter possibilities are therefore $`\ell_{1,1}`$ and $`\ell_{2,2}`$. The former misses body 2. The latter is four times the length of the shortest broken line from $`D_3`$ to $`D_2`$ via $`D_1`$. Perturb the supports of $`D_3,D_2`$ by opposite small constants. Their feet on this path move along the two normal legs by these constants, so the total length is unchanged. More precisely the shifted endpoints with the same middle vertex still satisfy the first-order minimum conditions for a convex sum on convex bodies, with positive leg lengths. This argument works for **every** small translation of any of the bodies. Such perturbations preserve the hypotheses, and are not translations. This proves the lower bound for one mark, not for collections of shorter marks.

Here is a quantitative version. As in [R], a compact analytic class means normalized triples with supports forming a compact set in the uniform norm on a fixed closed strip of positive width, holomorphic in its interior and with all triples satisfying the hypotheses. For normalization put the point of the moving body with outer normal $`(1,0)`$ at the origin in the initial configuration. Write $`d_0`$ for maximum support distance on the real circle in that frame, i.e. maximum Hausdorff distance. Fix any sufficiently small disk of measurements about zero.

**Theorem 2.** On such a class the inverse in Theorem 1 obeys

```math
                      d_0\le C\|L_i-\widetilde L_i\|_\infty^{\,c}     \tag{4}
```

on the disk, where $`c,C>0`$ are uniform. With at most N predetermined measurements of that mark the bound holds with the right side replaced by

```math
                  C\big(\exp(-c\sqrt N)+\varepsilon^c\big),          \tag{5}
```

where $`\varepsilon`$ is the maximum discrepancy at those measurements. The square root can be omitted for $`i=2,3`$. For $`i=1`$ it too may be omitted if one uses instead $`\ell_{2,2}`$ with three auxiliary readings of $`\ell_{1,1}`$, counted in the total N (for $`N<4`$ use the trivial diameter bound).

The exponential rate in N cannot be replaced by a superexponential one in general even by using arbitrary continuous real measurements. We make no optimal-rate claim for (5) with the single mark at $`i=1`$. The comparison concerns the amount of information, not computational complexity. We prove Theorem 2 in §§6–7.

### 2. Continuing a minimum

Throughout §§2–6 only the first body moves. For convenience translate it by $`-u`$. Put

```math
 F(u)=\tfrac12 L_1(-u)
   =\min\{|z-A+u|+|z-B+u|+|Q-B+u|:
                  A,B\in D_1,\ z\in D_3,\ Q\in D_2\}.               \tag{6}
```

For small u this is just the path $`1,3,1,2`$ with normal incidence at both ends, completed by reversing the path. To justify this and also the continuation, set

```math
           K=D_1-\operatorname{conv}(D_2\cup D_3),
```

where the difference means adding the reflected set. This is compact convex and does not contain the origin: any point of the hull outside the two bodies lies between points of the two. On the exterior of K the right side of (6) has a unique minimizer and is real analytic.

Indeed, the leg lengths are positive and none of the four vertex gradients can vanish. At z a vanishing gradient would put it between two points of $`D_1-u`$, and at $`B-u`$ it would put that point between z and Q. Hence each optimizing point is on its boundary with the gradient equal to a negative multiple of the outward normal. Uniqueness follows from convexity of the objective on the product of the four bodies: two distinct minimizing tuples would yield a minimum with an interior coordinate by strict convexity of the bodies. In arclength coordinates the restricted Hessian is positive definite, since the ambient Hessian is positive semidefinite and restriction adds strictly positive diagonal entries, curvature times gradient magnitude. Analyticity follows by implicit inversion.

For small u these first-order conditions are the reflection laws, with all open segments in the exterior by convexity and no eclipse. Conversely the completed cycle minimizes the cyclic convex sum by those same conditions and is the unique periodic path: for the full cyclic problem no gradient can vanish either, by convexity and no eclipse. This proves (6) locally. We continue the right side only, making **no** assertion that all the continued legs are unobstructed.

Two tables with the same response near zero have matching F near infinity. In fact for each of $`K,\widetilde K`$ there is an open set of strictly separating directions e, meaning $`e\cdot K<0`$ or its tilded counterpart. Choose one for each, not antipodal, and take a unit direction with positive dot product against both. The ray from zero in that direction avoids both sets. Thus the common domain component of zero includes the exterior of some large disk. The real analytic identity theorem gives the assertion.

### 3. A three-direction formula

Use the unit vectors $`n(a)=(\cos a,\sin a)`$ and $`t(a)=n'(a)`$. Write $`h_i`$ for the support function of $`D_i`$, so the contact point and its derivative are

```math
             C_i(a)=h_i(a)n(a)+h_i'(a)t(a),\qquad
             C_i'(a)=(h_i+h_i'')(a)t(a).
```

Use the following periodic functions, extending them by positive homogeneity to vectors in the usual way:

```math
 h(a)=h_1(a),\qquad g(a)=h_3(a+\pi),\qquad l(a)=h_2(a+\pi),
 \qquad A_0=h+g,\quad B_0=h+l .
```

For a homogeneous support H put $`s_H(v,w)=H(v)+H(w)-H(v+w)`$, with $`H(0)=0`$. Then on the exterior of K

```math
 \begin{split}
 F(u)=\max_{|v|=|w|=|p|=1}\big\{&
       u\cdot(v+w+p)-A_0(v)-A_0(w)-B_0(p)\\
                          &+s_g(v,w)+s_h(w,p)\big\}.                 \tag{7}
 \end{split}
```

Indeed replacing the three norms in (6) by dot products against $`v,w,p`$ gives a lower bound after minimization. The four support costs are

```math
                      h(v)+g(v+w)+h(w+p)+l(p).
```

At the minimizing tuple take the three actual directions of the vectors inside the norms. By the first-order conditions each vertex also minimizes the resulting linear functional. Thus the bound is attained, proving (7) without an interchange theorem.

At zero the maximizing v,w are distinct. If equal, the backwards ray from z meets $`D_1`$ first at both A and B, hence $`A=B`$. The normal at A is v, so the gradient at B forces p parallel to v, putting all three bodies on a common line. This is excluded. In particular

```math
                              2-|v+w|>0 .                            \tag{8}
```

### 4. Reading the sign at infinity

Let $`u=R n(a)`$, $`R\to\infty`$. Because the supports on the unit circle are bounded, every maximizing triple in (7) tends to $`(n(a),n(a),n(a))`$, uniformly in a. After division by R, in local angular displacements $`\xi,\eta,\zeta`$ from a, we have an analytic stationary problem in $`1/R`$, with limiting Hessian minus the identity. This gives a convergent expansion and the true maximizing triple. Use

```math
                P=A_0',\quad Q_0=B_0',\quad D=Q_0-P,\qquad
                m=(2P+Q_0)/3,\quad \rho=h+h''.
```

All functions here are evaluated at a. The angular displacements have first terms

```math
            (\xi,\eta,\zeta)=-R^{-1}(P,P,Q_0)+O(R^{-2}).
```

Indeed $`s_H`$ is zero through first order at coincidence, with quadratic part

```math
 s_H(n(a+x),n(a+y))
      =\tfrac14(H+H'')(a)(x-y)^2+O((|x|+|y|)^3).                    \tag{9}
```

This follows by replacing the argument of the last support by the vector of length $`2\cos((x-y)/2)`$ at angle $`a+(x+y)/2`$.

In particular the first defect in (7), unlike the second, contributes no term at order $`R^{-2}`$. Write

```math
              F(Rn(a))=3R-T(a)+J(a)/R+K_2(a)/R^2+O(R^{-3}).
```

Then

```math
 \begin{split}
 T&=2A_0+B_0,\qquad
 J=(2P^2+Q_0^2)/2=3m^2/2+D^2/3,\\
 K_2&=-\tfrac12(2P'P^2+Q_0'Q_0^2)+\tfrac14\rho D^2 .
                                                                    \tag{10}
 \end{split}
```

For example one can insert just the displayed first angular terms: the angular error is $`O(R^{-2})`$, so the value error at the stationary point is $`O(R^{-3})`$. Now $`m=T'/3`$ and $`2P^3+Q_0^3=3m^3+2mD^2+2D^3/9`$. Thus

```math
         K_2+\tfrac16(3m^3+2mD^2)'=
                    \tfrac14D^2\left(\rho-\tfrac49D'\right).         \tag{11}
```

The term linear in $`D'`$ resolves an apparent ambiguity. In fact the first harmonic of $`D'=l''-g''`$ is **nonzero**. For any of our supports H the first harmonic vector is

```math
       \frac1\pi\int_0^{2\pi} H(a)n(a)\,da
       =\frac1{2\pi}\int_0^{2\pi}\big(H(a)n(a)+H'(a)t(a)\big)\,da.    \tag{12}
```

This follows by integration by parts and gives the Steiner point of the body, a point of the body by convexity. The bodies for l and g are disjoint. Differentiating twice negates the first harmonic. In contrast the first harmonic of $`\rho`$ is zero.

By (10) the data determine $`D^2`$, and D is not identically zero. Two analytic square roots on the circle can differ only by an overall sign. By (11), on any arc where D does not vanish, and then by continuation, the data also determine $`\rho-4D'/9`$. Taking the first harmonic and using (12) fixes the sign of D uniquely. This determines $`\rho`$ globally.

### 5. Removing the constants

The radius $`\rho`$ determines h up to a linear function of $`n(a)`$, i.e. up to translation. Translate jointly to use the stated normalization. Since $`P=m-D/3,\ Q_0=m+2D/3`$, the rest of the data so far determine $`g,l`$ up to

```math
                            g\mapsto g+k,\quad l\mapsto l-2k .       \tag{13}
```

If two tables differ in this fashion with $`k>0`$, put a maximizing triple of the first one at zero into (7) for the second. Because the added constant on the circle extends homogeneously, the value increases by $`k(2-|v+w|)>0`$, by (8). For $`k<0`$ exchange the tables. Thus k is zero.

Now consider first variations. The variation of F is real analytic on the exterior of the original K. Indeed at any given translation in this exterior the minimum persists smoothly for small perturbations, and the derivative of the value equals the sum of the signed normal costs times the support variations. Explicitly, from (7) it is

```math
               -\dot h(v)-\dot g(v+w)-\dot h(w+p)-\dot l(p),        \tag{14}
```

with all arguments at the unperturbed maximizing triple. This follows either by differentiating the minimum on the bodies in normal-angle coordinates or by stationarity in (7). None of the vector arguments vanishes there. Thus a vanishing variation near zero vanishes also at infinity. The first three regular coefficients there have variations given by linearizing (10). To justify this with only $`C^3`$ differentiability of the deformation, (14) depends only on its first variation. We may replace the deformation by the original supports plus the deformation parameter times their analytic first variations; the implicit equations at infinity are then jointly analytic.

We obtain $`\dot m=0`$, $`D\dot D=0`$, so $`\dot D=0`$ by analyticity, and from (11) also $`\dot\rho=0`$. Remove the common translation and apply (14) at zero to the remaining constants in (13). Again (8) gives zero. The converse is immediate. Finally an analytic germ vanishing on (3) vanishes identically: after dividing by the largest common power of the second coordinate in the indicated basis, a nonzero germ has a nonzero one-variable series on the first axis, whose leading power cannot be canceled by a term $`O(e^{-1/s^2})`$. This proves Theorem 1.

### 6. The cost of continuation

We prove (4) for the move of body 1, the other two cases following from [R], Theorem 3, by the relabelling above. Denote by $`\delta\le1`$ a bound for the difference of the F values on the measurement disk. Say that a term is small by a power if it is bounded by $`C\delta^\theta`$, where $`\theta>0`$ and the constants are allowed to change finitely many times.

We recall the elementary analytic estimates of [R], §6. For bounded holomorphic functions on a fixed complex neighborhood of a compact interval, smallness by a power on a real subinterval of fixed positive length propagates to the entire interval and to any fixed number of derivatives, still by a power. On a sufficiently short interval, smallness by $`\varepsilon`$ at L Chebyshev roots gives the supremum bound $`C(L^C\varepsilon+e^{-cL})`$ there. Briefly, if the interval has radius b and the available disk radius $`10b`$, interpolation on the roots of $`T_L(x/b)`$ costs at most $`L^2`$ on the interval by the elementary derivative bounds for that polynomial. On the disk of radius $`2b`$ the cost is at most $`C^L`$ by the products of linear factors and the node derivatives. The contour at radius $`9b`$ gives remainder $`O((3/8)^L)`$. For propagation choose L a small constant times the logarithm of the inverse error, chain finitely many overlapping disks and use Cauchy estimates.

On a compact analytic class all equations above have uniform bounds in common small complex neighborhoods of the relevant real parameters whenever the real parameters stay in a compact part of their regular domains. This follows from the positive margins and the implicit equations in §§2–4: the real inverse matrices are uniformly bounded by compactness and all analytic coefficients and derivatives are bounded on smaller neighborhoods. Freezing the inverse at a real center gives a contraction on a uniform smaller polydisk. In particular at infinity we apply this to the divided angular equations and then to $`F(Rn(a))-3R`$ in the variable $`1/R`$; the pole has canceled.

When $`\delta`$ tends to zero the two normalized tables approach each other in the compact class. Otherwise two distinct limits would have the same germ, contrary to Theorem 1. We use this qualitative fact to choose common neighborhoods and branches, not for a rate. In particular there is a sector of directions of fixed positive angular width in which the rays of §2 avoid both forbidden sets by a fixed positive margin, for all sufficiently small $`\delta`$. To see the uniformity choose a strictly separating direction for each table and restrict to a small closed arc and a neighborhood of that table, then use compactness. For large $`\delta`$ all conclusions follow upon enlarging the constants.

For these directions first continue the comparison along the ray from the experimental disk to a fixed large radius interval $`[R_*,2R_*]`$, then in the reciprocal parameter from that interval to zero. This is a bounded number of applications of the estimates above. Thus $`T,J,K_2`$ differ by power small quantities on an arc of fixed length, hence globally in every fixed finite derivative norm by analytic continuation in the angular variable.

Consequently $`m,D^2`$ are power close. We can choose an arc of fixed positive length on which the untilded D is bounded away from zero uniformly: use (12) and compactness, or just nonvanishing somewhere for each table and compactness. On a shortened arc the corresponding tilded D has the same sign by qualitative closeness. Taking differences in (10) and (11), and continuing again, gives power bounds on $`D-\widetilde D`$ and $`\rho-\widetilde\rho`$. This yields power closeness of h by the normalization and $`C_1'=\rho t`$. Integration of the differences for $`g',l'`$ and use of T give (13) up to power small errors in the uniform norm. Those errors change (7) by power small amounts uniformly in the maximizing directions. Since (8) has a uniform positive margin by compactness, the comparison in §5 gives a power bound on $`|k|`$. This proves (4).

Finally sample on an $`L\times L`$ product Chebyshev grid inside a small fixed concentric square. Apply the interval bound twice. On the square the difference is at most $`C(L^C\varepsilon+e^{-cL})`$, which is useful for exact readings but needs a minor precaution for noisy readings. Use the union of these grids for dyadic L through the largest with $`2L^2\le N`$; this fits the budget. Apply the estimate at the largest available level not exceeding $`\log(1/\varepsilon)`$, with no such restriction at zero. Enlarging constants for bounded N or large errors, we obtain (5) by (4) on a smaller disk, reducing the exponent c if necessary.

### 7. Shorter paths with an auxiliary calibration

Translate $`D_1`$ by $`+u`$ in this section. Let $`G(u)=\ell_{2,2}(u)/4`$ and $`d(u)=\ell_{1,1}(u)/4`$. Thus

```math
 G(u)=\min_{X\in D_1+u}\big(\operatorname{dist}(X,D_2)+
                                   \operatorname{dist}(X,D_3)\big),
 \qquad d(u)=\operatorname{dist}(D_1+u,D_3).
```

The free feet for G are $`C_2(a),C_3(b)`$, with unit directions $`v=n(a),w=n(b)`$ pointing from those feet to X. As in §2 all contacts are unique and regular; in particular $`\nabla G=v+w`$. The two directions are neither equal nor opposite, by no eclipse. Thus the gradient gives both, initially unordered. The lines

```math
                X\cdot t(a)=h_2'(a),\qquad X\cdot t(b)=h_3'(b)
```

intersect transversely. If $`n(c)=-(v+w)/|v+w|`$, their intersection gives $`u=X-C_1(c)`$ as a local analytic function of $`a,b`$. This is a left inverse to the angle map, so these are regular local coordinates. Holding a fixed, $`dc=db/2`$ gives

```math
                \rho(c)=-\frac{2t(a)\cdot\partial_b u}
                                      {n(c)\cdot v}.                 \tag{15}
```

The result is unchanged by swapping a and b.

Just as in [R], it suffices to know the two-jets of G on two short perpendicular lines: along one of them c varies, so (15) gives $`\rho`$ on an arc. This recovers $`D_1`$ in the normalized frame by analytic continuation and integration. We now have the unordered pair of globally analytic functions $`h_2',h_3'`$, by using for each ray a line where its angle varies. The two functions cannot be identical: that would make the two disjoint bodies parallel with one containing the other.

Suppose for the moment we know also the value and gradient of d at zero. If $`n(q)=\nabla d(0)`$, the closest pair gives

```math
             h_3'(q)=C_1(q+\pi)\cdot t(q),\qquad
             h_3(q)=C_1(q+\pi)\cdot n(q)-d(0).                       \tag{16}
```

The first equality cannot hold for $`h_2'`$: the line would then contain points of all three bodies. This identifies the label. The second equality fixes the additive constant. The other constant follows from

```math
                          G(0)=X\cdot(v+w)-h_2(a)-h_3(b)             \tag{17}
```

at zero.

Even three predetermined readings suffice for the calibration. To see this, use $`d(0)`$ and the two values at $`s e_1,s e_2`$, with perpendicular axes and a sufficiently small **fixed** $`s>0`$. The two forward differences estimate $`\nabla d(0)`$ with uniform $`O(s)`$ error, by the same uniform implicit bounds as before. The discrepancy for the wrong label in the first equation of (16) is uniformly separated from zero by compactness. All the relevant angular derivatives are bounded. Hence at the estimated direction, normalized to unit length, the correct label is distinguished by the smaller absolute discrepancy, with a uniform strict gap. Once the label is known one need not use that estimated angle to fix the constant. Given a primitive H of $`h_3'`$, we have exactly

```math
                 h_3-H=\max_{q\in\mathbb R}
                      \{-h_1(q+\pi)-H(q)\}-d(0).                    \tag{18}
```

Indeed projection onto a unit vector bounds the distance from below in this support formula, with equality for the direction of the closest pair.

We spell out the stability implication. By compactness and the uniqueness just proved, small discrepancies in the two-jets of G on both segments and in the three calibration values imply qualitative closeness of the normalized tables. Thus the unordered directions now pair with their respective labels. If the discrepancies are at most $`\delta`$, the directions and their first derivatives differ by $`O(\delta)`$ on the segments. The inverse Jacobians and each angular speed on at least one of the lines admit uniform margins, as in [R], §6. Formula (15) and the continuation estimate give power closeness of the radii and then of $`C_1`$. The intercepts give power closeness of $`h_2',h_3'`$ on arcs, accounting for the angular errors by the uniform derivative bounds. This propagates to the full circle. Taking primitives with the same starting value and applying (18), then (17), yields $`d_0\le C\delta^c`$.

For completeness the line jets can be measured with exponential accuracy at linear cost. At dyadic levels L take the L Chebyshev nodes on each segment and on its translates by $`\pm s_L`$ in the transverse direction, $`s_L=s_*e^{-\beta L}`$. The interval estimate in §6 holds also for the first two tangential derivatives by the polynomial Markov inequality and Cauchy estimates on the analytic remainder. Transverse centered differences of the values and first tangential derivatives, with the second difference of the values, thus give a bound for the jet discrepancy

```math
                C\big(s_L+s_L^{-2}(L^C\varepsilon+e^{-c_0L})\big).
```

Here $`s_*`$ is a small fixed constant and $`0<2\beta<c_0/2`$. Take all dyadic levels with $`12L\le N-3`$ and in the estimate select the largest one with $`L\le c_1\log(1/\varepsilon)`$, for small fixed $`c_1>0`$, again ignoring that restriction for zero error. The claimed exponential estimate follows. For either of the other moving labels, use [R] directly.

The lower bound in [R], §7, applies unchanged: perturb one **fixed** body other than the moving one by unit-sphere trigonometric sums in $`N+1`$ modes multiplied by $`\eta e^{-C N}`$, for all N, adding the original well separated disk table for compactness in a narrow strip. The normalization is untouched. Antipodal points agree under any N continuous real readings by Borsuk–Ulam, and have supremum distance bounded below by a constant times $`e^{-C N}`$ by orthogonality. This finishes Theorem 2.

**Companion.** [R] [*A six-bounce response determines three analytic scatterers*](a-six-bounce-response-determines-three-analytic-scatterers.md), §§1–7.
