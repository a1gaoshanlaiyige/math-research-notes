# Exact coincidences at the logarithmic offset of an open billiard
## One movable boundary, integer samples, and the first term after cancellation

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim.*

> **导读**　平面上有三座凸障碍。光线每圈两次打到 3 号，两次之间分别在 1、2 号之间往复。用两个整数 m、n 标记这种周期。沿着一条斜率大于一的有理射线取周长，即使只留下任意稀的无穷子列，通常也能识别一条同宿轨道附近的动力学。可是把第二个整数往下移大约一个对数，结论会变。
>
> 这里的例外发生在真实解析边界上。任给一张表，固定第 3 座及另外一座，只改余下那座的形状，就能让无穷多个周长逐项完全相同，连附近的解析动力学却都不共轭。可以先指定有限多条别的周期轨道不许动。可行的对数系数正好是先前证明排除不掉的那一列。
>
> 随便取落在这些曲线旁边的整数点也不行。消去第一项之后必有一道不为零的算术误差，迫使这些点非常稀。这也解释了为什么这里的反例不影响整条射线的识别结果。

### 1. What a single boundary can hide

An open table consists of three disjoint compact convex bodies in the plane with regular real analytic boundaries of positive curvature. No line meets all three. We use the labels, double marks and homoclinic orbit of [Osterman, author version, pp. 3–4](https://arxiv.org/pdf/2208.12244):

```math
 \begin{aligned}
  w_m&=3(12)^{m-1}1,\qquad l_{m,n}=L(w_m w_n),\\
  \mathcal K&=\text{the collision orbit of }(21)^\infty 3(12)^\infty
                                      \text{ and its limiting two-cycle}.
 \end{aligned}                                                      \tag{1}
```

Here L denotes the length of a cyclic billiard polygon, repetitions counted in full. Write $`\mu\in(0,1)`$ for the stable multiplier of the closest two-cycle of bodies 1 and 2, per two steps, and $`\lambda=\log(1/\mu)`$.

**Theorem 1.** Start with any open table. Choose **either** body 1 or body 2 to vary. Prescribe

* relatively prime positive integers $`a>b`$, with $`c=a/b`$;
* any $`j=bs`$ with s a positive integer;
* any nonempty open interval of real numbers;
* any finite set of admissible cyclic words, possibly empty.

There are arbitrarily small real analytic changes of that one boundary, leaving the polygons of the prescribed words unchanged, with the following properties.

1. The closest orbit and its multiplier do not change. The first difference of the scalar exponent of its area normal form is in degree

```math
                          q-1,\qquad q=(1+c)j.                      \tag{2}
```

There is no local analytic conjugacy of collision maps carrying the first compact set (1) onto the second, even without a requirement on the differential of the conjugacy or on the flight times.
2. On an infinite sequence of integer pairs with $`m\to\infty`$, the two marked perimeters agree **exactly** and

```math
                 n=cm-\frac{\log m}{j\lambda}+\delta+o(1),           \tag{3}
```

with $`\delta`$ in the prescribed interval. In fact uncountably many $`\delta`$'s in that interval can be realized, with the changed boundary and the sequence allowed to depend on $`\delta`$.

Smallness may be required in the uniform norm on a sufficiently narrow fixed complex strip of a parametrization. There is no assertion about a prescribed infinite sequence of indices.

For context, [R, *One ray of lengths at a billiard homoclinic orbit*](one-ray-of-lengths-at-a-billiard-homoclinic-orbit.md), Theorem 1, gives local analytic conjugacy, including exact symplectic and flight-time identities, from equality along any unbounded subsequence of $`n=cm+O(1)`$, $`n>m`$, if at least one base exponent is nonconstant. It also gives this conclusion at any sublinear but unbounded drift from that ray, with absolute drift tending to infinity, apart from bounded neighborhoods of (3). The positive integers j with $`cj`$ integral are precisely the ones in Theorem 1. At least one of the two exponents in our examples is nonconstant. The hypothesis on the position of the changed scatterer matters: when 1 and 2 are fixed and the third stays on its prescribed side, even arbitrary infinite subsets of (1) suffice for geometric recovery by [*One visit or two: the precision of a static billiard measurement*](one-visit-or-two-the-precision-of-a-static-billiard-measurement.md), Theorem 1. Nothing here contradicts a rigidity statement for the full family of marks.

We also give a restriction on how often (3) can work. In the next theorem one may change any or all of the boundaries. A matching is as in [R, (2)]: a local analytic conjugacy on (1), preserving the marked itinerary, for which the difference of the pulled-back and original canonical primitives is $`du`$, and the difference of flight times is $`u\circ F-u`$, with F the first collision map and u analytic.

**Theorem 2.** Suppose

```math
       m\to\infty,\qquad n/m\to c=a/b>1,\qquad cm-n\to+\infty,       \tag{4}
```

and the two marked lengths agree up to an error eventually smaller than $`e^{-Bm}`$ for every $`B>0`$. If there is no matching, then:

* The two multipliers agree and (3) holds with a single constant $`\delta`$ and $`j=bs`$ as above. The first differing order of the scalar exponent is at least $`(1+c)j-1`$.
* With an odd cut $`b_0`$ as in §2, put $`k=m-b_0,\ l=n-b_0,\ h=ak-bl`$. There is a real polynomial R of degree s with positive leading coefficient, and there are $`E\ne0,\ u>0,\ v,w\ge0`$, with $`u,v,w`$ integers, such that

```math
         k-R(\mu^{-h})\sim E\, k^{v/j}(\log k)^w\mu^{u k/b}.          \tag{5}
```

In particular the error **cannot be zero**, even in the exact length problem.
* For any fixed $`D>0`$, at most $`2(s+2)`$ distinct pairs on the list have $`X\le m\le \exp(X^D)`$ for all sufficiently large X. If $`\mu`$ is algebraic there are at most $`s+1`$ pairs in $`X\le m\le\exp(\eta X)`$ for some $`\eta>0`$. If in addition the coefficients in R are algebraic, the infinite list is impossible.

Thus, for example, under (4) unbounded counts per window of the first kind force a matching with no algebraicity or nonlinearity assumption. We do not assert the numerical count bounds are sharp.

For related problems with **maximizing** polygons inside one convex curve, compare *Exactly equal marked perimeters on an exceptional diagonal* and *Transcendence degree and the spacing of marked-length samples*. The roles of the integers are different here: h in (5) is only logarithmic in k, and the base of its exponential need not be algebraic. We use neither result.

### 2. Coordinates, lengths and the cut

We use [R, §§2 and 5] and the local facts in [A, *Analytic conjugacy near the whole trapped set of an open billiard*](analytic-conjugacy-near-the-whole-trapped-set-of-an-open-billiard.md), §§2–4. We recall the normalizations. At the periodic point on 1 the two-step return N and reversal act by

```math
              N(X,Y)=(X e^{-\phi(I)},Y e^{\phi(I)}),\quad
              I=XY,\qquad (X,Y)\mapsto(Y,X),
              \qquad \phi(0)=\lambda.                               \tag{6}
```

The chart preserves area, with canonical primitive $`Y\,dX`$ up to an exact differential. Cut the excursion from time $`-b_0`$ to $`b_0`$, where the visit to 3 has time zero and $`b_0`$ is sufficiently large and odd. Its graph at the two cuts has the form

```math
 \begin{aligned}
  (I/Y,Y)&\longmapsto(X',J/X'),\\
  dS&=\log Y\,dI+\log X'\,dJ,\qquad S(0,0)=0,\\
  A&=a_*^2,\quad a_*=Y(0,0)=X'(0,0)>0,\qquad
  P=2(S-(I+J)\log a_*),\quad
  \Omega(I)=\int_0^I(\phi(x)-\lambda)\,dx .                          \tag{7}
 \end{aligned}
```

In particular I,J are independent coordinates by transversality, S is symmetric, and $`P,\Omega`$ vanish through first order. The corrected length of this excursion (subtract the endpoint difference of the primitive correction of the chart) is $`C+I\log Y+J\log X'-I-S`$. Changing $`b_0`$ to $`b_0+2r`$ for a positive integer r sends

```math
 \begin{aligned}
   a_*&\longmapsto \mu^r a_*, & C&\longmapsto C+2rL_*,\\
   P&\longmapsto P-2r(\Omega(I)+\Omega(J)),& L_*&=L(12).
 \end{aligned}                                                      \tag{8}
```

Indeed Y and $`X'`$ at the new cuts acquire factors $`e^{-r\phi(I)}`$ and $`e^{-r\phi(J)}`$. The corrected length at zero acquires $`2r`$ periodic returns.

With $`k,l`$ as in Theorem 2, let $`t=\mu^k,\ z=\mu^{l-ck},\ t'=t^c z=\mu^l`$. For all large k and l we have

```math
 \begin{aligned}
   l_{m,n}&=(k+l)L_*+2C+\mathcal F(t,t';k,l),\\
   \mathcal F&=\operatorname{stat}_{x,y}
   \left\{x(\log(x/(At))-1)+y(\log(y/(At'))-1)
                   +k\Omega(x)+l\Omega(y)-P(x,y)\right\},\\
   x&=At e^{P_x-k\Omega'(x)},\qquad y=At'e^{P_y-l\Omega'(y)}.         \tag{9}
 \end{aligned}
```

The scaled critical coordinates $`x/(At),y/(At')`$ are analytic in $`t,t',kt,lt'`$ at zero and equal one there. Thus $`\mathcal F`$ begins with $`-A(t+t')`$, with error $`O((t+t')(kt+lt'))`$. At common $`L_*,C,\mu,A`$, linear interpolation of $`\Omega,P`$ with parameter $`\theta`$ gives

```math
              \partial_\theta\mathcal F
                  =k\Delta\Omega(x)+l\Delta\Omega(y)-\Delta P(x,y),    \tag{10}
```

where $`\Delta`$ takes final minus initial and x,y are evaluated at $`\theta`$. The local estimates are uniform on the interpolation. These identities use the critical equations, not differentiation of an asymptotic error with respect to a table parameter.

We note a strengthening of the obstruction to conjugacy at common $`A,\mu`$. Suppose a local analytic conjugacy maps the compact sets (1) to one another. Composing with a finite iterate at the target aligns time zero on the nonperiodic orbit, hence all phases. Such an iterate is available locally by compactness and transversality of the finitely many successive collisions. On the base chart any such map reads

```math
                       (Xg(I),Y f(I)) .                              \tag{11}
```

Indeed its linear part is diagonal, and at the first other weight (first exponent minus second different from 1 or $`-1`$, respectively) the conjugacy equation has a nonzero linear divisor and no forcing from the allowed weights. Here no area assumption is used. By applying the map at both remote cuts, (8) gives $`g(0)=f(0)=1`$. Its Jacobian $`(I g(I) f(I))'`$ is invariant under transport, since both physical maps preserve area in canonical coordinates. Consequently its values at I and J on the excursion graph agree, using cuts sufficiently remote to be in the conjugacy chart. This comparison holds on a neighborhood of $`(0,0)`$ in the two **independent** arguments, so the Jacobian is constant, necessarily one. Thus $`I g f=I`$, and the conjugacy equation requires equality of $`\phi`$. A difference in (2) rules this out.

### 3. A local jet lemma for one scatterer

Here and below the position parameter for defining deformations can be the polar angle from an interior origin of the chosen obstacle. Its radial function is positive and analytic by strict convexity and transversality to rays. Keep that origin fixed and use radial variations. Canonical coordinates on a section are position parameter and the corresponding momentum, so a change of boundary parameter with the cotangent change of momentum presents no problem.

**Lemma 3.** For either choice of the variable obstacle in Theorem 1, fix its position and tangent at the periodic site, and the radial values and first derivatives at any prescribed finite set of sites on it. For any fixed $`r\ge2`$ the remaining map

```math
 \left(\lambda,\ [I^2]\Omega,\ldots,[I^r]\Omega,\ 
        C,\ \log a_*,\ P_{[2]},\ldots,P_{[r]}\right)                  \tag{12}
```

has surjective differential, with the $`P_{[i]}`$ taking values in symmetric homogeneous forms of degree i. Fixing the periodic radial jet through any sufficiently high finite order, the differential onto the part starting at C is still surjective. Real trigonometric polynomial variations suffice. These statements hold at any cut chosen sufficiently far for the local graph, by (8).

We give details of the analytic dependence and locality in the proof, since changing a finite list of Taylor coefficients of an abstract excursion need not by itself say anything about billiard tables. The argument uses the axis method of *Almost invisible perturbations of an analytic billiard*, adapted to the repeated positions forced by reversal.

**Charts.** In a sufficiently small neighborhood of the table, in the supremum norm on a fixed narrow strip of its analytic radial function, (12) is analytic. For clarity, local flight maps are given by the chord-length generating functions with nonzero twist at the relevant collisions. They are analytic on fixed smaller neighborhoods by the implicit function theorem with room for differentiation. At the base translate the fixed point and diagonalize symplectically, using stable and unstable vectors with equal positive position components. Reversal is linear swap in this basis. We outline a uniform construction of (6).

Scale both arguments by a common small factor, undone afterwards. The map becomes $`L+G`$, $`L=\operatorname{diag}(\mu,\mu^{-1})`$, with G small in the sum of absolute Taylor coefficients at radius two and vanishing through degree one. Write $`\chi=\mathrm{id}+H`$ with weights $`1,-1`$ absent from the respective components of H, and $`N_l=(X l(I),Y/l(I))`$, using l here only for a function. Solve

```math
 l=\mu+[G_1\circ\chi]_1/X,\qquad
 [H_i]_d=\frac{[G_i\circ\chi]_d}{l^d-L_{ii}}
 \quad(d\ne1\text{ for }i=1,\ d\ne-1\text{ for }i=2).              \tag{13}
```

Brackets with a single subscript here retain a weight, including its monomials. In the coefficient sum norm at radius one the inverse factors are uniformly bounded analytic multipliers near $`l=\mu`$: use a geometric series for large positive d and multiply top and bottom by $`l^{-d}`$ first for large negative d. Composition has spare radius. The implicit derivative of left minus right in the unknowns at $`G=0`$ is the identity. This solves all but weight $`-1`$ of the second component of the conjugacy equation. A first residual $`c_0 Y I^i`$ there contributes, up to sign, $`\mu(i+1)c_0 I^i`$ at degree $`2i`$ to the weight-zero part of the determinant equation, impossible since the weight-zero parts of $`\det D\chi`$ and $`(\det D\chi)\circ N_l`$ coincide. Thus the equation holds.

The chart commutes with swap: conjugating it by swap gives another solution with the same absence of weights, by reversibility and uniqueness in (13). Its invariant Jacobian density depends only on I by weights; denote it by $`J_0(I)`$. Precompose by $`(X\sqrt{g(I)},Y\sqrt{g(I)})`$ with $`\int_0^{I g(I)}J_0(t)\,dt=I`$. This preserves reversal and makes the chart canonical, with the corresponding substitution in l. All these operations are analytic on smaller fixed neighborhoods. The jet of the chart and exponent to any finite order uses only a finite jet of the return, by the triangular degree recursion in (13). This construction also fixes the gauge: a symplectic change commuting with the ordered normal form and reversal can only be a simultaneous sign, by (11) and the determinant.

Write $`\Psi`$ for the resulting chart from (6) to physical variables, and $`B`$ for the correction with $`\Psi^*(p\,ds)=Y\,dX+dB`$, $`B(0)=0`$. On the excursion the finite graph (7) persists analytically by transversality and is still the coded orbit at zero: the two tails lie on the axes and the finite itinerary persists. This proves the stated local dependence. In particular all uses below along finite-dimensional analytic changes are on uniform boxes.

**Locality.** We may lengthen the cut when proving the differential statement. At sufficiently large positive times of the parity belonging to our chosen obstacle, the site parameters on the homoclinic tail are strictly ordered toward the limiting periodic site. In fact in the chart they are projections of geometrically decreasing positive axis coordinates, with a nonzero positional derivative at zero, also at the other phase by the strict cone property of [A, §2]. Their only repetitions sufficiently far out are their reversals at the corresponding negative times: the finitely many earlier sites different from the limit can be avoided. Choose $`r+1`$ such positive times, avoiding the prescribed finite set. Take a still more remote cut. Select disjoint small intervals about the chosen sites containing no other sites of the orbit except their reversals. Write E for the complement in the parameter circle. All base pieces on the two axis segments between the origin and the cuts, iterated toward the origin, use only positions in E on the chosen obstacle. Indeed at each phase the projected segment stays between the limiting position and an outside-tail site by the same nonzero derivative. The intervals can be chosen with strict margins.

For a radial variation f whose jet vanishes at the periodic site through a sufficiently large K, we need, for any prescribed finite u,

```math
    \|\dot\Psi\|_{C^u(\mathrm{axes})}+\|\dot B\|_{C^u(\mathrm{axes})}
                            \le C_u\|f\|_{C^K(E)} .                 \tag{14}
```

All ambient derivatives at those axis points are included. Here and in this proof K can be increased. To check (14), denote the physical two-step map by T and put $`V=(D\Psi)^{-1}\dot\Psi`$. Differentiate $`T\Psi=\Psi N`$:

```math
        V(Nz)=DN(z)V(z)+D\Psi(Nz)^{-1}\dot T(\Psi z)-\dot N(z).
```

By finite jet dependence $`V,\dot N`$ vanish through any sufficiently high preassigned order H at the origin for K large. The first $`u+1`$ ambient derivatives and the value of $`\dot N`$ vanish identically on the axes by the form of N. Use the recurrence to express the $`u+1`$ jet at z via jets successively closer to zero, using the inverse relation when necessary. Each step has operator norm at most a fixed C on these jets, independent of H. At step i the forcing from $`\dot T`$ is at most

```math
          C_H\|f\|_{C^K(E)}\,|z_i|^{H-u-1},
                     \qquad |z_i|=\mu^i|z|.
```

Indeed all ambient derivatives through order H of the varied local map at those axis positions are bounded by the indicated smooth norm, by differentiating the two generating equations; Taylor expansion of each needed derivative is along the axis. A shift of step by one only changes the constant. The terminal V jet has the same vanishing estimate with a constant possibly depending on f. Taking $`C\mu^{H-u-1}<1`$ kills the terminal term and bounds the sum. Differentiating the equation for $`dB`$ and integrating on the segments gives (14). This estimate avoids requiring that analytic approximations to real bumps be small on a complex disk.

**Excursion jets.** Let $`s_i(I,J)`$ be the positional parameter at an interior time i on the excursion graph. Write $`g_i(I,J)`$ for the derivative of the two adjacent chord lengths with respect to unit radial displacement at that site, with the neighbors held fixed. At the homoclinic orbit it is strictly negative: the length gradient is a negative multiple of the outward normal, and the radial direction makes a positive dot product with that normal. Let U be the chosen set of positive times. For f as in (14), with K sufficiently large,

```math
 \dot C-\dot S(I,J)=
   \sum_{i\in U\cup(-U)} g_i(I,J) f(s_i(I,J))+\mathcal R(I,J),
 \qquad \|j_0^r\mathcal R\|\le C_r\|f\|_{C^K(E)} .                  \tag{15}
```

In fact in the variation of the corrected length in §2 at fixed I,J, motion of the interior points in their parameters cancels by reflection. Endpoint parameter terms are terminal minus initial $`p\,\dot s`$; after correction, the part from moving the endpoints in chart coordinates is $`I\,\partial\log Y+J\,\partial\log X'`$, where $`\partial`$ is parameter variation. This cancels the two terms from differentiating the expression in §2. The explicit changes of the chart and B are controlled by (14); the other, unselected, radial contributions are controlled by the same real norm by the finite chain rule. This proves (15).

The linear forms $`d s_i(0,0)`$ at distinct **times** are pairwise independent. A common null direction would give a Jacobi field with two positional zeros. The pinned boundary Hessian between these zeros is positive definite, since it is the sum of a positive semidefinite ambient length Hessian and a positive diagonal from curvatures and reflection cosines. Two consecutive zeros also give zero state by twist. Hence the field would vanish identically, contrary to I,J being coordinates. By reversal

```math
                 s_{-i}(I,J)=s_i(J,I),\qquad g_{-i}(0,0)=g_i(0,0).
```

The newly prescribed degree-d Taylor coefficients of f at the chosen sites contribute at degree d the symmetrizations of the powers $`(d s_i)^d`$, multiplied by nonzero constants. They span all symmetric forms of degree d for $`1\le d\le r`$: before symmetrization any $`d+1`$ of the positive-time forms give a Vandermonde basis. Constants control C. This is triangular in the degree, and symmetric linear forms control $`\log a_*`$. Choose real smooth test variations supported inside the intervals with the prescribed jets there. Approximate them in $`C^K`$ on the real circle by trigonometric polynomials with exact vanishing through K at the periodic site and through first order at the finite prescribed sites. For instance divide the bumps first by the product of sufficiently high powers of $`1-\cos(s-s_0)`$ at those excluded sites, approximate smoothly by Fourier sums and multiply back. By (15) the corresponding analytic variations approximate an onto matrix in the finite-dimensional target. Thus finitely many such variations suffice. Formula (8) gives the same conclusion for the original cut, since the periodic coefficients in use do not vary.

**Periodic jets.** To complete (12), take the variable obstacle as phase origin of the two-step return; its exponent is unchanged by this choice because the two phases are symplectically conjugate. A variation starting with a nonzero order $`2d`$ term at the closest site, $`1\le d\le r`$, and preserving the other prescribed first jets, first changes the two-step length generating function with positional endpoint displacements $`u,v`$ by

```math
                           c_1 u^{2d}+c_2 v^{2d},
                         \qquad c_1+c_2\ne0.                         \tag{16}
```

The middle impact is eliminated at a nonsingular pinned extremum; the two endpoint radial derivatives are equal and nonzero. Such variations are obtained by the same trigonometric products. For $`d=1`$ the mixed derivative is unchanged to first order but the sum of the pure second derivatives changes, hence the trace and $`\lambda`$ change (the trace is minus that sum divided by the mixed derivative). For $`d\ge2`$ the change of the map begins in degree $`2d-1`$. Pulled back by the inverse linear return it is a Hamiltonian vector with Hamiltonian (up to sign) (16) evaluated at the two linear positions. This follows by differentiating $`p=-S_u,\ p'=S_v`$ for the generating function, or by differentiating the primitive identity at fixed input and cancelling the term $`p'\dot v`$. The positions are $`a_0 X+b_1Y,\ a_0\mu X+b_1\mu^{-1}Y`$ with $`a_0 b_1\ne0`$. The coefficient of $`I^d`$ is therefore

```math
                       (c_1+c_2)\binom{2d}{d}(a_0 b_1)^d\ne0.
```

Changing chart in this degree adds a linear homological difference, whose resonant projection vanishes. Earlier chart jets can be kept unchanged: the recursion (13) first sees the variation in degree $`2d-1`$, and the area correction first affects that degree as well. Thus the exponent changes in degree $`d-1`$, without changing its lower coefficients. This gives the independent periodic rows, and (15) fills all remaining rows. Lemma 3 follows. $`\square`$

### 4. Freezing old polygons and making another length equal

Fix the initial table and a cut usable throughout a small strip neighborhood. We now prove Theorem 1. In (9) prescribe common $`L_*,\mu,C,A`$ and choose a small nonzero $`\epsilon`$. Put

```math
      \Delta\Omega_{[\,\le q\,]}=\epsilon x^q,\qquad
      \Delta P_{[\,\le q\,]}=\epsilon B A^{q-2j} x^j y^j .             \tag{17}
```

The brackets here denote Taylor polynomials. We will keep a positive B in an open bounded interval with compact closure in $`(0,\infty)`$. This interval can be chosen arbitrarily before choosing $`\epsilon`$; its relation to (3) is given below. Since $`2j<q`$, (17) is a prescription on (12) at $`r=q`$, with the closest sites and tangents kept fixed. As additional fixed sites on the variable boundary take all impacts of the finite family of prescribed polygons. Keeping radial values and first derivatives there fixes the polygons exactly, by the reflection law and uniqueness of the itinerary. The finite-dimensional implicit function theorem on a set of independent columns of Lemma 3 realizes (17), initially at an interior $`B_0`$, with $`\epsilon`$ sufficiently small. From now on keep $`\epsilon`$ fixed.

At any stage we have a current second table and finitely many words already fixed, counting any previous exact length agreements. We can vary B about its current value at fixed remaining data (17) on a real analytic arc of second tables that preserves these words' polygons on the second table. Indeed apply Lemma 3 there with the current finite set of impact parameters, now possibly very large. We need no uniform size of this arc as the number of fixed words increases.

Choose a large positive integer h. For integer k with $`ak\equiv h\bmod b`$, put

```math
              l=(ak-h)/b,\qquad z=\mu^{-h/b},\qquad z^j=\mu^{-s h}.
```

Take k nearest in this progression to $`B_0 z^j`$, writing $`B_0`$ now for the current B. For large h we have $`l>k>0`$, and $`k=B_0 z^j+O(1)`$. Throughout a small closed arc as above, by (9), (10) and (17),

```math
          \frac{\Delta l_{m,n}}{\epsilon A^q t^q}
                            =k-B z^j+o(1),
            \qquad m=k+b_0,\quad n=l+b_0.                           \tag{18}
```

For clarity, $`x=At(1+O(kt))`$, $`y=At^c z(1+O(kt))`$; the remaining $`\Omega`$ term in y after division is $`O(k t^{(c-1)q}z^q)`$, and terms above total degree q contribute at most $`O_\epsilon(k t)`$. The errors from the two leading monomials are $`O_\epsilon(k^2t)`$. All these bounds tend to zero since $`z^j\asymp k`$. Uniformity is only needed on the particular arc in that step.

The two values $`B=(k\pm1)/z^j`$ lie on the arc for h sufficiently large and give opposite signs. Consequently an exact zero occurs with $`B=B_0+O(z^{-j})`$. Its table can be taken as close as desired to the current table. Freeze the new polygon as well. Iterate, always increasing h and k, requiring the changes on the fixed strip and in B to be summable with arbitrarily small sum. The limit is analytic, and stays in the open class by curvature, separation and strict non-eclipse on a small neighborhood; the radial position constraints are closed there. All earlier words retain their exact agreements. The finite data (17) at the limit hold by continuity, and (11) excludes even the bare local conjugacy in Theorem 1.

At the limit the chosen pairs still have $`k/z^j\to B`$, by convergence of the successive coefficients. Therefore

```math
             n-cm+\frac{\log m}{j\lambda}
                      \longrightarrow (1-c)b_0+\frac{\log B}{j\lambda}.
```

Choose the allowed B interval so that the right side lies in the prescribed open interval. One can branch at every stage: use two admissible k's at the same h, separated by $`3b`$, both within $`4b`$ of $`B_0 z^j`$. Their intervals $`[(k-1)/z^j,(k+1)/z^j]`$ are disjoint. Require all subsequent B changes to keep the two subtrees in disjoint open intervals, by making their sums sufficiently small. Infinite binary choices then give uncountably many distinct limiting constants. This proves Theorem 1. $`\square`$

For example the very first case $`c=2,\ j=1`$ fixes the exponent through degree one, changes it in degree two and uses the mixed quadratic coefficient of P. The multiplier of the initial table can be algebraic: two equal disks of radius one and closest gap $`d>0`$ have $`\mu^{1/2}+\mu^{-1/2}=2(1+d)`$, by the one-step linearized collision matrix in [A, §2] or the chord Hessian. This realizes any desired $`\mu\in(0,1)`$. A sufficiently small third disk far away on the perpendicular bisector satisfies non-eclipse, since directions of lines meeting both first disks are bounded away from that bisector's direction. There is no algebraicity requirement on the deformed boundary.

### 5. The first unavoidable arithmetic error

Assume (4) and no matching. We derive (5). The first four common data $`L_*,C,\mu,A`$ follow successively from (9): divide by $`k+l`$, subtract the leading term, take k-th roots of the absolute remainder after the constant, then divide by $`-(t+t')`$. Here $`l/k\to c>1`$. At least one of $`\Delta\Omega,\Delta P`$ is nonzero by [R, §5].

Let q be the order of $`\Delta\Omega`$, and p the least weight $`i+cd`$ of a nonzero coefficient $`\Delta P_{id}=[x^i y^d]\Delta P`$; use infinity for a zero germ. In the current notation

```math
            r=ck-l=h/b\to\infty,\qquad z=e^{\lambda r}=e^{o(k)} .
```

The two exponent terms in (10), if present, together have leading term $`k\Delta\Omega_q A^q t^q`$. Among the terms of P at weight p, the largest second exponent j wins, its extra factor being $`z^j`$. Indeed (9) gives the relative asymptotics and one can truncate above a fixed total degree exceeding the weight. Thus the small discrepancy requires

```math
 p=q<\infty,\qquad j>0,\qquad b\mid j,\qquad
            k\asymp z^j .
```

Otherwise one leading term alone survives, which is incompatible with the precision in Theorem 2. At weight q symmetry gives $`i\ge d`$, since otherwise the transposed term would have smaller weight. Hence $`q\ge(1+c)j`$. In particular $`s=j/b\ge1`$. Define the degree-s polynomial

```math
             R(Z)=\frac{1}{A^q\Delta\Omega_q}
                     \sum_{i+cd=q} A^{i+d}\Delta P_{id} Z^{d/b}.    \tag{19}
```

It has positive leading coefficient by the cancellation, and $`k/R(z^b)\to1`$, which proves (3).

It is not enough to truncate at the first cancellation: if the integer k could coincide with $`R(z^b)`$, some elementary spacing arguments below would fail. To see the next error, substitute

```math
                T=t^{1/b},\qquad t'=T^a z,\qquad l=ck-r .
```

For the moment allow $`k,r,z`$ to be independent. By (9)–(10) the normalized difference has a formal expansion

```math
       \frac{\Delta\mathcal F}{A^q\Delta\Omega_q T^{bq}}
                = k-R(z^b)+\sum_{\nu\ge1}T^\nu B_\nu(k,z,r),          \tag{20}
```

where all $`B_\nu`$ are polynomials. This follows either by recursion in the scaled critical equations or analyticity in $`t,t',kt,lt'`$. At physical arguments, and also with k in the polynomial coefficients replaced by $`R(z^b)`$, the tail after any fixed order D is $`O(T^{D+1}(1+k)^{C_D})`$, because $`z,r=O(k)`$. In this latter substitution T is kept fixed. One may verify the estimate by truncating the analytic series above total degree $`D+bq`$ before substitution.

**Lemma 4.** Some $`B_u(R(z^b),z,r)`$ with $`1\le u\le(a-b)q`$ is not identically zero.

**Proof.** In (20) put $`k=R(z^b)`$, and differentiate with respect to the independent r at fixed T,z. In the unnormalized action the derivative of the difference is exactly

```math
                     -(\Omega_1(y_1)-\Omega_0(y_0)),                  \tag{21}
```

where indices 0 and 1 distinguish the tables. This is a derivative at fixed $`t'`$, not the derivative along the exponential curve. Compute weights in powers of $`t=T^b`$ with polynomial coefficients in z,r. Both critical points have initial terms $`x=At,\ y=Az t^c`$, and

```math
 \begin{aligned}
     x_1-x_0&=O(t^q),\\
     y_1-y_0&=t^q D(z)+o(t^q),\qquad
       D(z)=\sum_{i+cd=q} d A^{i+d}\Delta P_{id} z^d\ne0.            \tag{22}
 \end{aligned}
```

Here O and o refer to formal orders. Indeed the right sides of the two critical equations have Jacobian rows of orders at least 1 and c in x,y after evaluation at the small solutions (that is, each entry carries the corresponding outer factor). Their direct differences start at order q or later, with the y equation at order q given by $`y\Delta P_y`$, since $`cq>q`$. Subtraction and inversion of identity minus that Jacobian, integrated between the two points if necessary, give (22).

The direct difference in (21) before its minus sign starts with $`\Delta\Omega_q A^q z^q t^{cq}`$. If neither exponent has a common nonzero term below order q in $`\Omega`$, displacement of y enters later. Otherwise let g be the first such order, $`2\le g<q`$. The displacement term starts with

```math
                g\Omega_{0,g}(Az)^{g-1} D(z)t^{q+c(g-1)}.
```

At equal weights these two terms cannot cancel: $`q-g+1=q/c>j`$, so the latter has z-degree $`g-1+j<q`$. Thus (21) has a nonzero coefficient by weight $`cq`$. The leading term of (20) was independent of r, proving the assertion. $`\square`$

Take the least such u. At the physical $`z=e^{\lambda r}`$ the nonzero polynomial $`B_u(R(z^b),z,r)`$ is asymptotic to a nonzero constant times $`z^v r^w`$, by first maximizing the z exponent and then the r exponent. In the expansion through u, restoring k to its actual value in each $`B_\nu`$ changes the sum by $`O(T(1+k)^C |k-R(z^b)|)`$. The measured difference, even after division by $`T^{bq}`$, is smaller than any fixed power of T. Hence

```math
               k-R(z^b)\sim -T^u B_u(R(z^b),z,r).
```

Since $`z^b=\mu^{-h}`$, $`k\sim R_s z^j`$ with $`R_s>0`$ the leading coefficient, and $`r\sim(\log k)/(j\lambda)`$, this is (5).

### 6. Counting near-integers with an exponential argument

We give the arithmetic argument separately to distinguish the effect of the multiplier from that of the excursion coefficients. Let $`\rho>1`$ be real, R a real polynomial of degree $`s\ge1`$ with positive leading coefficient. Suppose distinct pairs of positive integers h,k tending to infinity satisfy, for some $`\omega>0`$,

```math
           0<|k-R(\rho^h)|=\exp(-\omega k+O(\log k)).                \tag{23}
```

For sufficiently large indices h determines k, and increasing h increases k by at least a fixed factor greater than one, since $`k\sim R_s\rho^{sh}`$.

Take any $`s+2`$ rows with increasing h and write H for an upper bound for all their h's. Form the integer polynomial

```math
                 D(x)=\det[\,1,\ x^{h_i},\ldots,x^{s h_i},\ k_i\,]_i .
                                                                        \tag{24}
```

Both degree and log coefficient sum norm are $`O(H)`$. At $`x=\rho`$ subtract the R column combination from the last column. The minors are Vandermonde determinants on $`y_i=\rho^{h_i}`$, at most $`e^{CH}`$ and at least one in absolute value for sufficiently large indices. Thus, denoting the first k in these rows by K,

```math
                 |D(\rho)|=\exp(-\omega K+O(H))                      \tag{25}
```

provided $`H\le\eta K`$ for sufficiently small fixed $`\eta>0`$. Indeed each subsequent error in (23) loses a fixed exponential factor in K, beating the possible cost of the minors and the powers of k. The same upper bound without a lower bound follows just from expansion.

If $`\rho`$ is algebraic, any nonzero value of (24) there has modulus at least $`e^{-CH}`$, by taking norms after clearing a fixed denominator raised to the degree. This contradicts (25) for $`\eta`$ sufficiently small. If the coefficients of R are algebraic as well, apply the same argument directly to $`k-R(\rho^h)`$ in a fixed number field, using $`h=O(\log k)`$, to exclude (23) altogether.

For arbitrary $`\rho`$, we claim that $`s+3`$ rows are impossible if their first k is K and $`H\le\eta\sqrt K`$, again with some sufficiently small fixed $`\eta`$. Index rows $`0,\ldots,s+2`$. Let $`D_0`$ be (24) on the first $`s+2`$ rows and $`D_1`$ on the last $`s+2`$. First,

```math
                              |D_1'(\rho)|\ge e^{-CH}.              \tag{26}
```

To check this, subtract the column polynomial $`R(x^{h_i})`$ before differentiation. Differentiating columns other than the last at $`\rho`$ gives at most $`e^{-\omega k_1+CH}`$ by (23). Differentiating the last gives up to a nonzero fixed factor the determinant with last column $`f(y_i)=y_i R'(y_i)\log y_i`$. Divide by the Vandermonde to get the divided difference of order $`s+1`$. On the range in question

```math
                   f^{(s+1)}(y)\sim s R_s s!/y\quad(y\to\infty),
```

so the divided difference is at least $`c e^{-CH}`$ by the mean value theorem. This proves (26).

On a fixed small neighborhood of $`\rho`$, both polynomials and their first two derivatives are bounded by $`e^{CH}`$. By (25)–(26) the second polynomial has a real zero $`\rho_*`$ within $`e^{-\omega k_1+CH}`$ of $`\rho`$, enlarging C as needed: the derivative keeps its sign and at least half its modulus over the required interval. Since $`k_1/K`$ is bounded below by a fixed number greater than one, (25) gives

```math
                     0<|D_0(\rho_*)|=\exp(-\omega K+O(H)).           \tag{27}
```

But this nonzero algebraic value has modulus at least $`\exp(-C H^2)`$. Indeed the primitive minimal polynomial Q of $`\rho_*`$ divides $`D_1`$ over the integers and has degree $`O(H)`$ and Mahler measure at most $`e^{CH}`$. The latter follows by multiplicativity and the coefficient sum bound, integrating log modulus on the unit circle (the mean for a factor $`x-z`$ is $`\log^+|z|`$). In the nonzero integer resultant of Q and $`D_0`$, bound all factors except $`D_0(\rho_*)`$ by the coefficient sum norm of $`D_0`$ times $`\max(1,|z|)^{\deg D_0}`$ at the corresponding roots z, and include the leading coefficient of Q to the power $`\deg D_0`$. This gives the asserted lower bound. It contradicts (27) for $`\eta`$ small, proving the claim.

### 7. Consequences for sampling

Apply §6 with $`\rho=1/\mu`$ using (5). We have $`h\asymp\log m`$, $`k=m-b_0`$ and a pair h,k specifies m,n. In the algebraic multiplier case the window $`X\le m\le e^{\eta' X}`$ has $`H\le\eta K`$ for $`\eta'`$ small enough, giving at most $`s+1`$ pairs. In general, on

```math
        [X,X^{2D+2}]\qquad\text{and}\qquad
        [X^{2D+2},\exp(X^D)]
```

separately, $`H=o(\sqrt K)`$, so each contributes at most $`s+2`$ pairs. This proves all of Theorem 2. $`\square`$

In the examples of §4 the polynomial (19) is simply $`B Z^s`$. In particular if the initial multiplier is algebraic, the **single** coefficient B in these examples must be transcendental. Even its two-sample constraint is severe: in (24) one can keep just $`x^{s h_i}, k_i`$ for a monomial, since the constant coefficient is now known to vanish. The argument of (25) and the algebraic lower bound then show that any two successive large m's in such an example satisfy $`\log m_{\rm next}\ge\eta m`$ for some $`\eta>0`$.

The integer choices in §4 are made during the construction, not after imposing a uniform grid of marks. The examples show actual loss of dynamical information on extremely sparse samples at the specified offsets. The counting argument explains why the same mechanism cannot hide a different analytic germ on every scale.
