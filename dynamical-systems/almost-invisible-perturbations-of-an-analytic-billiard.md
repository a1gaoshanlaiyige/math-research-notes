# Almost invisible perturbations of an analytic billiard
## A jet submersion and a small-divisor obstruction to one mark per scale

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　固定一个有理转数。沿用双层测量的标号，每个外层下标 n 只量一个最大周长。深度取 n，任意稀的无穷子列都能看见周期轨附近的解析动力学；但换成某些常数乘 n 再向下取整，结论就变了。两张真正的解析桌，连周期轨的正规形都不同，所量的周长却可以比总反射次数的任何指数还接近。差值仍非零，这里不把精度反例当作精确等谱。
>
> 一个长多边形里，反复出现的一对等待和只出现一次的接缝，其周长改变量能够异号。我们让每对只提供一个固定系数，而接缝提供一个与 n 成正比的系数，最后用取整把两部分抵消。关键是这些系数可以在真实桌形上分别指定。证明用到接轨上的几个顶点：在这里改变曲线的不同阶导数，能独立改变局部作用函数的任意有限阶展开。

### 1. The counterexample

For a bounded positively curved planar billiard with regular analytic boundary write $`L_{P,Q}`$ for the maximum perimeter of a Q-step inscribed polygon of winding P, with lifted increments in $`[0,1]`$ in a positive period-one parameter. Use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$.

Fix a reduced $`v=p/q\in(0,1)`$. Use the class with a unique maximizing periodic orbit up to cycling, hyperbolic, and a unique increasing minimizing connection up to lift and time, transverse. More precisely, for lifted periodic sites $`a_i`$ in increasing order with one step advancing p sites, the connection minimizes excess negative chord length, subtracting $`q\beta(v)`$ per q steps, between

```math
 z_{iq+j}-ip\longrightarrow
 \begin{cases}
 a_{jp}&i\to-\infty,\\
 a_{1+jp}&i\to+\infty ,
 \end{cases}
 \qquad 0\le j<q.
```

We identify q-block shifts with lift correction. Require also $`\Phi'(0)\ne0`$ for the exponent in the analytic area normal form of the q-return

```math
      (X,Y)\longmapsto (X e^{-\Phi(I)},Y e^{\Phi(I)}),\qquad
           I=XY,\quad \ell=\Phi(0)>0,\quad \mu=e^{-\ell}.             \tag{1}
```

Take $`0<b<q,\ pb\equiv-1\bmod q,\ h=(pb+1)/q`$, and put

```math
 \begin{aligned}
  (U,V)&=(pn+h,qn+b),\\
  (\mathcal P,\mathcal Q)&=m(2U+p,2V+q)+(U+e p,V+e q),
                        \qquad e\in\{0,1\}.
 \end{aligned}                                                       \tag{2}
```

Both markings are primitive since $`qU-pV=1`$.

**Theorem 1.** Start from **any** table in the class above. Fix e and any nonempty open interval of positive slopes. Prescribe a sequence of positive integers $`n_j`$ with

```math
                   \frac{\log n_{j+1}}{n_j^2}\longrightarrow\infty .
                                                                    \tag{3}
```

In any preassigned neighborhood of the first table in the uniform norm on a sufficiently small fixed complex strip, there are examples for uncountably many slopes $`\kappa`$ in the interval, with a second table in that neighborhood for each slope. The two tables are in the stated class, have the same $`v`$-orbit with the same tangents, the same $`\beta(v),\beta'_+(v)`$, and the same $`\Phi`$ through degree three. Their coefficients of $`I^4`$ in $`\Phi`$ are **different**. Yet at

```math
               n=n_j,\qquad m=\lfloor\kappa n_j\rfloor
```

one has, for every $`C>0`$,

```math
 0<\big|L_{\mathcal P,\mathcal Q}
          -\widetilde L_{\mathcal P,\mathcal Q}\big|
                                   =O_C(e^{-C\mathcal Q})           \tag{4}
```

for all sufficiently large j. The sign can follow any prescribed pattern. One can require

```math
             0<|\kappa n_j-m-1/2|
                          \asymp n_j^3 e^{-\ell n_j}                \tag{5}
```

if the nonvanishing condition (23) below holds; without it the right side is always an upper bound. In particular the construction can be made with Liouville numbers.

The same assertion with $`O_C(e^{-Cn})`$ in place of the error in (4) holds under just $`\log n_{j+1}/n_j\to\infty`$. In both versions the two tables fail even local symplectic conjugacy at the periodic orbit, also allowing anti-symplectic conjugacy to the inverse: this follows from uniqueness in (1), since the switch $`(X,Y)\mapsto(Y,X)`$ turns the inverse back into (1).

Here are our inputs.

* [C, *Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), §§2–3, 9: the action convention, openness of the class and existence of analytic examples for each v. The openness here also follows in finite smooth regularity by the compactness and Jacobi-field proof there.
* [D, *A diagonal in the double Farey spectrum of a convex billiard*](a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md), §2: the word and uniform localization. We spell out below the step for the second sign.

For comparison, [N, *One mark per scale at a nonlinear billiard saddle*](one-mark-per-scale-at-a-nonlinear-billiard-saddle.md) gives recovery at the weaker precision in n if the depth is exactly a fixed convergent Puiseux function along infinitely many observations (in particular $`m=n`$), or if the sample counts in $`[X,e^{cX}]`$ are unbounded for every $`c>0`$, subject to the hypotheses there. Its necessary exceptional approximation to an algebraic function has an example here with just the affine function $`\kappa n-1/2`$. No inverse result of [N] is used.

### 2. The jet map

For a fixed large integer R cut the connection from time $`-Rq`$ to $`Rq+b`$ with offset $`2Rp+h`$. Thus both cuts are in the chart (1) at phase zero, because $`1+bp=qh`$. Parameterize the graph of this excursion by

```math
       (I/e^r,e^r)\longmapsto(-e^s,-J/e^s),\qquad
                    dS=r\,dI+s\,dJ,\qquad S(0,0)=0.                \tag{6}
```

Here $`I,J`$ are coordinates by transversality and the signs use eigenvectors pointing towards increasing position as in [C, §3]. Fix the chart convention below; initially we do **not** equalize the two constant logs. Write $`S_{[j]}`$ for the ordinary homogeneous part of degree j in two variables and put $`c_*=\beta'_+(v)/q`$.

**Theorem 2 (jet submersion).** In the analytic category the map

```math
   \Lambda_r=
   \big(\beta(v),\ c_*,\ \Phi_0,\ldots,\Phi_{r-1},
                          S_{[1]},\ldots,S_{[r]}\big)              \tag{7}
```

has surjective differential for every fixed integer $`r\ge1`$, with R sufficiently large. Here $`\Phi_j=[I^j]\Phi`$; the use of r as an order in this assertion is separate from the logarithm in (6). With the positions and tangents of the periodic vertices fixed, omit the first component of (7) and the restricted differential is still onto. With arbitrarily high prescribed finite periodic jets fixed, one may freely prescribe the differential of $`c_*,S_{[1]},\ldots,S_{[r]}`$. Real trigonometric polynomial multipliers of the parametrization suffice for all assertions, taking an interior origin. The map is analytic in a small neighborhood in the norm of a fixed narrow complex strip.

The proof will give a localized form of the last assertion. Choose any $`r+1`$ distinct interior times of the cut, and disjoint small parameter intervals at their sites containing no other site of the entire connection or periodic orbit. All the site parameters of the connection are distinct modulo one: at each time they lie strictly inside the indicated periodic gap, and within the same gap the q-block translates are strictly ordered, by [C, §2]. In particular these intervals exist. In a variation $`\dot\gamma=f\gamma`$ vanishing to sufficiently high order at the periodic sites, the differential of the last quantities in (7) is given by an explicit finite sum at the selected sites up to an error controlled by a fixed finite smooth norm of f on the complement. The estimates are uniform on a small analytic neighborhood using the continued sites. This locality matters since one cannot localize a nonzero analytic perturbation by support.

### 3. Uniform charts and their variations along the axes

Here is the analytic normalization we use, including why control on the real tails suffices for the derivative. We give the construction to make the choice of gauge precise; the weight calculation is also used in *Recognizing an ellipse from arbitrarily sparse stars in a wide analytic strip*, Lemma 1.

Translate the fixed point to zero and diagonalize symplectically, normalizing the two positive position components equally. These choices depend analytically on the germ of the q-return. The latter on a fixed complex neighborhood depends analytically on the parametrization in the uniform norm of a strip, by analyticity of the negative chord length near the orbit, the twist, and the implicit function theorem with a margin in the strip for differentiation. A common small scaling of both coordinates, undone at the end, writes the map as $`L+R_0`$ where $`L=\operatorname{diag}(\mu,\mu^{-1})`$, and $`R_0`$ is small in the sum norm of absolute power-series coefficients at radius two, vanishing through degree one. This scaling preserves the property of being area preserving.

Seek $`\chi=\mathrm{id}+h_1`$, tangent to the identity, with the resonant weights $`1,-1`$ absent in the respective components of $`h_1`$; weight means first exponent minus second. Use $`N_l=(Xl(I),Y/l(I))`$. The equations for $`(L+R_0)\chi=\chi N_l`$, apart from weight $`-1`$ in the second component, are

```math
 l=\mu+[R_{0,1}\circ\chi]_1/X,\qquad
 [h_{1,i}]_a=\frac{[R_{0,i}\circ\chi]_a}{l^a-L_{ii}}
       \quad(a\ne 1\text{ for }i=1,\ a\ne-1\text{ for }i=2).        \tag{8}
```

The brackets in (8) retain the indicated weight with its monomials. The coefficient sum norm at radius one makes these analytic equations. Indeed the inverses of the denominators are bounded analytic multipliers uniformly in a near $`l=\mu`$: for large positive a expand about $`-L_{ii}`$, for large negative a multiply numerator and denominator by $`l^{-a}`$ and use the geometric series. Summing over weights is bounded, the division by X is on series divisible by X, and composition has spare radius. The derivative of left minus right in the unknowns is the identity at $`R_0=0`$. The analytic implicit function theorem applies.

A first residual $`c YI^j`$ in component two would contribute $`\mu(j+1)c I^j`$ to weight zero of the determinant equation at degree $`2j`$, whereas the weight-zero parts of $`\det D\chi`$ and $`(\det D\chi)\circ N_l`$ agree. So there is no residual. The invariant density is then $`J_0(I)=\det D\chi`$ by weights. Precompose $`\chi`$ with $`(X,Yg(I))`$ where $`\int_0^{I g(I)}J_0(v)\,dv=I`$, replacing $`l(I)`$ by $`l(Ig(I))`$. This makes the chart canonical. All operations are analytic on smaller fixed radii. Undo the linear choices to get the chart $`\Psi`$ and (1). Its jet to any finite order is determined by a finite jet of the original germ: in (8) at a new homogeneous degree only earlier nonlinear terms occur on the right before division, and the area correction is triangular as well. A symplectic conjugacy of two ordered normal forms has only the resonant weights by comparison at the first other degree. Thus it reads $`(Xg_1(I),Yg_2(I))`$ and area implies $`(Ig_1g_2)'=1`$, giving uniqueness of the scalar function.

For large R the graph (6) now varies analytically on a small fixed box, by the finite segment map and transversality. The continued connector is still the minimizing one by [C, §9]. Define the endpoint correction B on the chart by

```math
               \Psi^*(p_0\,ds_0)=Y\,dX+dB,\qquad B(0)=0,
```

using the position $`s_0`$ and momentum $`p_0`$. If $`A`$ denotes the negative chord sum on the finite excursion minus terminal B plus initial B, [C, §3] gives

```math
 A=(2Rq+b)\beta(v)+c_*+I r+J s-I-S(I,J).                          \tag{9}
```

Indeed the state differential is $`I\,dr+J\,ds-dI`$. The constant is calibrated by a one-excursion polygon closed by a long local wait, whose excess over its period times $`\beta(v)`$ tends to $`c_*`$, the local wait excess tending to zero. In particular $`c_*`$ is analytic. No differentiability of a minimum over an unbounded collection of labels is required.

**A tail estimate.** Choose the above $`r+1`$ times in advance, then R sufficiently large, or any interior times for an already sufficiently large R. Write E for the complement of the chosen site intervals. For any fixed derivative order h there is a finite K such that if f vanishes at the periodic vertices through order K, then

```math
 \|\dot\Psi\|_{C^h(\mathrm{axes})}
       +\|\dot B\|_{C^h(\mathrm{axes})}
                      \le C\|f\|_{C^K(E)} .                        \tag{10}
```

Here the axes mean the two **segments** from the origin to the cuts, and the norms include all ambient derivatives at these points. One may take K larger freely.

To justify which real arcs are used, in the outgoing segment iterate **backwards** by q steps and in the incoming segment **forwards**. All iterates in normal coordinates are axis segments. For each intermediate vertex of a q-step piece the position on the segment runs monotonically between the periodic point and the corresponding connector site on the outside tail. Indeed at zero the positional derivatives of the two eigenvectors are nonzero at every phase, so for large R these projections on small axis segments are strictly monotone. In the periodic gap these arcs lie between a limiting endpoint and an outside-tail site, missing all strictly interior sites of the cut by the strict q-block order. Shrink the selected site intervals to miss the closed union of these arcs. This remains true with a margin on a sufficiently small neighborhood.

Here are details of the derivative estimate. Write N for (1), F for the q-return. With K large, $`\dot\Psi,\dot N`$ vanish through any preassigned high order H at the origin by (8), since the periodic position, momentum and all required jets stay fixed to first order. In particular $`\dot N`$ and its first $`h+1`$ ambient derivatives vanish **on** the axes by (1) if H is large enough. Differentiate $`F\Psi=\Psi N`$ at a fixed chart argument. In terms of $`A_0=(D\Psi)^{-1}\dot\Psi`$ it gives

```math
 A_0(Nz)=DN(z) A_0(z)+D\Psi(Nz)^{-1}\dot F(\Psi z)-\dot N(z).
                                                                    \tag{11}
```

On the axis in question use the linear recurrence (11) or its inverse to express the field at z by its values at points $`z_i=N^{\pm i}z`$ closer to zero and the successive forcing terms. Work on ambient jets of order $`h+1`$ at each point. In one step composition by $`N^{\pm1}`$ and multiplication by the derivative factors and their inverses have norms bounded by a fixed C on these jets, by the chain rule. Thus after i steps the cost is at most $`C^i`$, independent of H. Forcing from $`\dot F`$, evaluated on these jets, is at most

```math
                 C_H\|f\|_{C^K(E)}\, |z_i|^{H-h-1}
```

at the corresponding point (shifting the index by one is immaterial). In fact differentiating the q-step generating equations up to any fixed order uses only finitely many derivatives of f at the intermediate and end positions of those pieces, with bounded coefficients. The mixed derivatives of the negative chord length are separated from zero. The derivatives of $`\dot F\circ\Psi`$ of orders up to $`H`$ are thus bounded on the axis segments by that norm of f for K large. Taylor expansion **along the axis** for each ambient derivative gives the stated estimate. The terminal jets of $`A_0`$ have the same order of vanishing, possibly with a constant depending on f, by analyticity. Take H large enough that $`C\mu^{H-h-1}<1`$ with strict margin. The terminal term tends to zero; the sum is bounded as claimed. The equation for $`dB`$, differentiated and integrated along the axes with fixed value at zero, gives (10). All finite estimates here persist uniformly on a small strip neighborhood of the table. In particular (10) does not require an analytic approximation to a supported bump to be small on a fixed complex disk over the periodic sites.

### 4. Controlling the excursion jets

Write $`s_i(I,J)`$ for the finite excursion positions in graph coordinates (6), and $`w_i(I,J)`$ for the derivative of the two incident **negative** chord lengths under unit radial scaling at the interior vertex i. At the connector $`w_i(0,0)<0`$ since the gradient of perimeter points normally out by reflection and the origin is interior. Use the same notation, with one chord only, for the endpoints.

**Localized differential.** For f as in (10), with K large enough for order r,

```math
 \dot c_*-\dot S(I,J)=
      \sum_{i\ {\rm selected}} w_i(I,J) f(s_i(I,J))+\mathcal E(I,J),
 \qquad
            \|j^r_0\mathcal E\|\le C_r\|f\|_{C^K(E)} .              \tag{12}
```

Here $`j^r_0`$ denotes the jet through degree r at the origin. In the left side $`\dot S`$ is for the primitive normalized at zero in (6).

Indeed vary (9) at fixed I,J. In the physical excursion action the variation at fixed positions is the full displayed sum with **all** vertices, the other terms being just terminal minus initial $`p_0\,\dot s_0`$ by reflection. After B corrections, motion of the endpoint arguments inside the chart contributes $`I\dot r+J\dot s`$, cancelling exactly the two corresponding terms of (9). The two explicit changes of chart give terminal minus initial

```math
          (p_0\circ\Psi)\,\dot\Psi_{\rm pos}-\dot B ,
```

whose jets are bounded by (10) since they are taken at the two cuts. The remaining unselected vertex contributions are bounded by the ordinary chain rule. Also $`\dot\beta(v)=0`$. This proves (12).

The linear forms $`d s_i(0,0)`$ at distinct sites of the cut are pairwise independent. Indeed $`I,J`$ are coordinates on the initial state. A nonzero tangent giving zero positional variations at both sites would be a Jacobi field vanishing at those two indices. On the intervening finite segment the pinned Hessian is positive definite: it is nonnegative by minimality, and any kernel vector extended by zero would have zero energy in the one-site enlargement at both ends. Nonnegativity on the enlargement would put the extension in its kernel; the strictly negative off-diagonal coefficients then propagate zeros from outside. Thus the field vanishes on the entire segment, and two consecutive zeros give zero state by twist. This reasoning also covers consecutive sites.

Prescribing independently a smooth radial r-jet at the selected $`r+1`$ sites now spans the entire target $`(c_*,S_{[1]},\ldots,S_{[r]})`$ at the differential level. At degree j the new Taylor coefficients give the $`j`$-th powers of $`d s_i`$, multiplied by nonzero numbers. These span the binary forms of degree j by the Vandermonde determinant on any $`j+1`$ of the distinct projective directions. The constant part in (12) is $`\dot c_*`$, and the rest is $`-\dot S`$. Take such variations supported inside the selected intervals; approximate by real trigonometric polynomials in $`C^K`$ on the real circle, imposing exact vanishing to the required order at the periodic sites. This is possible by smooth Fourier approximation and a fixed finite interpolation correction, for example by using products of high powers of $`1-\cos(2\pi(s-s_i))`$ at the other sites and powers of $`\sin(2\pi(s-s_*))`$ at the prescribed one. The estimates (10)–(12) show that the corresponding **analytic** variations converge in the target to the specified triangular system. Hence some finite collection is onto. This proof uses the localized estimate, not continuity in a complex norm of the approximating sequence.

For the periodic coefficients use one periodic vertex as the phase origin. Impose arbitrary order two and higher even jets there, zero through first order there and through high order at the other vertices. A variation starting with a nonzero term of order $`2j`$ controls $`\Phi_{j-1}`$ without affecting earlier coefficients. To recall the argument of [C, §9], [F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), §6, use the local q-step generating function with endpoint displacements u,w. The interior positions are eliminated at a nonsingular pinned extremum. The first variation begins

```math
                       c_1u^{2j}+c_2w^{2j},\qquad c_1+c_2\ne0       \tag{13}
```

by the nonvanishing radial derivative of the two incident lengths. For $`j=1`$ the mixed Hessian entry does not change and the sum of the two pure ones does, changing the trace and hence $`\ell`$. For $`j\ge2`$ take linearized position $`aX+b'Y`$ in symplectic eigen-coordinates with $`ab'\ne0`$, by twist. The change of the map at degree $`2j-1`$, pulled back by the inverse linear return, is the Hamiltonian vector with contraction equal to minus the differential of (13) evaluated on the linearized endpoints, by [F, (20)]. Its Hamiltonian has resonant coefficient

```math
                        (c_1+c_2)\binom{2j}{j}(ab')^j\ne0 .
```

Lower jets agree, so the changed coordinate term at degree $`2j-1`$ is a linear homological difference with zero resonant projection (or remove earlier commuting gauges as in [F]). This forces a change of $`\Phi_{j-1}`$. The parameterization of the target in (7) therefore adds independent rows, while the connector variations already give all remaining outputs without changing any of these periodic coefficients. Finally an overall scaling changes $`\beta(v)`$ with nonzero derivative, completing Theorem 2. $`\square`$

In particular with fixed periodic vertices and tangents the ordinary finite-dimensional analytic implicit function theorem gives a local analytic section prescribing all remaining data of (7). Use a finite family of the trigonometric polynomial multipliers just constructed, and shrink their coefficients until the required strip norm is small.

### 5. One repeated contribution and one seam

We now prove Theorem 1. Use the same R in both tables. Take all constant and linear terms of their excursion primitives equal, with the constant zero. Put

```math
 \widehat S(I,J)=S(I,J)-r_* I-s_* J,\quad
 a=-e^{r_*+s_*},\qquad r_*=S_1(0,0),\quad s_*=S_2(0,0).
```

Set $`k=n-2R,\ t=\mu^k`$, and

```math
        x=a\mu^e,\qquad y=a\mu^{1-e},\qquad
        g=\Phi'(0)\ne0,\qquad \Omega(I)=\int_0^I(\Phi(u)-\ell)\,du .
```

These data except the higher coefficients of $`\Omega`$ are to be common. The cyclic word has $`m+1`$ X's with wait $`k+e`$, m Y's with wait $`k+1-e`$, and one edge from X to X, the other edges alternating. In fact write $`d=2m+1,\ A=dn+m+e`$. The crossing bounds in [D, §2] use $`\lfloor rA/d\rfloor,\lceil rA/d\rceil`$ on every string of r increments. For $`r=1,2`$ the minority is isolated and the counts differ by one. Uniform localization there uses only $`A/d\to\infty`$. These arguments apply also to the second sign; the winding and period are $`pA+dh,qA+db`$.

Write $`b_i=x,y`$ according as site i is X or Y, and $`e_i=e,1-e`$ respectively. By the stationary action in [C, §3], [D, §2],

```math
 \begin{split}
 \frac{-L_{\mathcal P,\mathcal Q}-\mathcal Q\beta(v)-d c_*}{t}
    &=\operatorname{stat}\Big\{\sum_i f_i(B_i)
                              -\sum_i S_t(B_i,B_{i+1})\Big\},\\
 f_i(B)&=B(\log(B/b_i)-1)+(k+e_i)\Omega(tB)/t,\\
 S_t(B,B')&=\widehat S(tB,tB')/t .
 \end{split}                                                       \tag{14}
```

Here the edges are directed in time order. Adding the two endpoint linear contributions uses just $`r_*+s_*`$. Every measured optimizer is in the small boxes $`B_i\to b_i`$; this applies uniformly in the given small analytic family. Indeed in the localization proof a converging sequence of tables tending to a member of the family gives the same limiting periodic orbit and normalized connector for that member by [C, §9]. A strict crossing threshold persists after shrinking the family.

Let $`\Delta`$ mean new minus old. We prescribe

```math
 \begin{gathered}
  \Delta c_*=\Delta\beta(v)=0,\qquad
  \Delta\Omega(I)=\delta I^5+O(I^6),\\
  \Delta\widehat S(I,J)
       =\epsilon R_4(I,J)+W_5(I,J)+O((|I|+|J|)^6),\\
            R_4(X,Y)=(X-Y)^2(X-\mu Y)(Y-\mu X).
 \end{gathered}                                                     \tag{15}
```

Here $`\epsilon`$ is a small nonzero real number, $`W_5`$ a small homogeneous quintic, and $`\delta`$ will be proportional to $`\epsilon`$. These specifications are free by Theorem 2 with $`r=5`$. We keep $`\mu`$ and a fixed, and interpolate the primitives in (14) linearly to compute the difference; this interpolation itself need not come from tables.

The stationary equations are uniformly invertible near the centers for small $`t,kt`$, even for independent complex values of these two parameters. Indeed each graph derivative is $`O(t)`$ with its first derivatives, while the derivative of $`\log(B/b_i)`$ has nonzero limit. Resetting each site by inversion of $`f_i'`$ against the two neighboring derivatives gives a contraction in supremum norm with constant $`O(t)`$, uniform in the number of sites. This proves uniqueness, analytic dependence on any additional small parameters and estimates on a common smaller polydisk. In particular uniformly in the interpolation

```math
 B_i=b_i+t(d_i-k g b_i^2)+O(t^2(1+k)^2),
 \quad d_i=b_i\big\{\partial_2 S_{[2]}(b_{i-1},b_i)
             +\partial_1 S_{[2]}(b_i,b_{i+1})-e_i g b_i\big\}.       \tag{16}
```

Only the two X's along the seam have a different $`d_i`$ from those of an alternating word.

Since the arguments are stationary, the derivative along the interpolation is the sum of explicit changes of the terms. The order $`t^3`$ from $`R_4`$ vanishes on every pair of limiting letters. Define

```math
  K_\mu=\mu(1-\mu)^3(1-\mu^2)>0,\qquad
  \delta=\frac{2\epsilon g K_\mu}{1+\mu^5}.
                                                                    \tag{17}
```

In a single alternating pair of sites and its two edges the coefficient of $`k t^4`$ in the difference of (14) is

```math
 \delta(x^5+y^5)+2\epsilon g
       \{x^2\partial_1R_4(x,y)+y^2\partial_2R_4(x,y)\}=0.            \tag{18}
```

Indeed, writing $`a,\mu a`$ in either order, the expression in braces is $`-K_\mu a^5`$. The two endpoint displacements in (16) have the same k coefficient as elsewhere. The extra X contributes $`\delta x^5`$, while both derivatives of $`R_4`$ vanish on the diagonal. Consequently

```math
 \begin{split}
  \frac{-\Delta L_{\mathcal P,\mathcal Q}}{t^5}
      &= B m+A k+C+O((m+1)t(1+k)^2),\qquad A=\delta x^5\ne0,\\
  B&=B_0-W_5(x,y)-W_5(y,x),\qquad
  C=C_0-W_5(x,x).
 \end{split}                                                       \tag{19}
```

To be explicit, take $`d_X,d_Y`$ to be the bulk values of (16), and $`d_X^-,d_X^+`$ the seam values at the first and second end of the X to X edge. Then

```math
 \begin{aligned}
  B_0&=\delta(e x^5+(1-e)y^5)
    -2\epsilon\big(d_X\partial_1R_4(x,y)+d_Y\partial_2R_4(x,y)\big),\\
  C_0&=\delta e x^5
     -\epsilon(d_X^-+d_X^+-2d_X)\partial_1R_4(x,y).
 \end{aligned}
```

Each seam endpoint is incident with just one alternating edge. Taylor remainders in (19) use (16) in $`t^3 R_4`$, one displacement in $`t^4 W_5`$ and $`t^4(k+e_i)\delta B_i^5`$, and the analytic remainders of (15). The division by the extra t accounts for passing from (14) to the actual length.

The two linear readings of $`W_5`$ are independent: use $`(X+Y)^5,(X-Y)^2(X+Y)^3`$. For $`\kappa`$ varying in a closed nontrivial positive interval inside the prescribed open one set

```math
       B=-A/\kappa,\qquad C=A(2R-1/(2\kappa)).
```

Both are uniformly small if $`\epsilon`$ is small. Choose $`W_5`$ analytically by the two readings, and apply the section following Theorem 2. This gives a real analytic family of actual second tables in the prescribed neighborhood. The periodic positions and tangents stay fixed. All the remainders in (19) hold also after one derivative in $`\kappa`$ at **fixed integers** n,m: the stationary solutions and the estimates used above admit complex extension on a fixed neighborhood of the compact slope interval, so this follows by Cauchy's estimates. Localizing the actual maxima only on the real interval suffices.

### 6. Selecting the slope

For $`m\asymp n`$ the measured function is now

```math
        F_{n,m}(\kappa)=\frac{-\Delta L_{\mathcal P,\mathcal Q}}{t^5}
             = A\left(n-\frac{m+1/2}{\kappa}\right)
                                   +O(n^3 e^{-\ell n}).            \tag{20}
```

Its derivative in absolute value lies between fixed positive multiples of n. Whenever the point $`(m+1/2)/n`$ stays inside the interval at distance at least $`1/n`$ from its ends, there is a simple zero $`\kappa_{n,m}`$ within $`O(n^2e^{-\ell n})`$ of that point. This uses only the intermediate value theorem and the derivative bounds.

Put $`d'=2`$ for (3), or $`d'=1`$ for the weaker precision. Define

```math
        H_j=\sqrt{n_j^{d'}\log n_{j+1}},\qquad
               \frac{H_j}{n_j^{d'}}\to\infty,\qquad
               \frac{H_j}{\log n_{j+1}}\to0.
```

For each eligible m at $`n=n_j`$, take a closed interval next to the corresponding zero on the side giving the prescribed sign of $`\Delta L`$, on which

```math
             e^{-H_j}\le |F_{n_j,m}(\kappa)|\le 2e^{-H_j}.           \tag{21}
```

It has length comparable to $`e^{-H_j}/n_j`$ by monotonicity and the derivative bounds, and throughout it

```math
       |\kappa n_j-m-1/2|\le C n_j^3 e^{-\ell n_j},
       \qquad m=\lfloor\kappa n_j\rfloor .                            \tag{22}
```

The lengths of these intervals are much larger than $`1/n_{j+1}`$. Thus starting at any sufficiently late level we can nest at least two disjoint intervals of the next level inside each current one, by the equally spaced centers and their displacement bound. The resulting uncountable set of slopes gives the conclusion by (21), since $`\mathcal Q\asymp n_j^2`$. All irrational slopes retained are Liouville numbers by (22), using the rational approximants $`(2m+1)/(2n_j)`$; discard the countable rational slopes.

### 7. The scale of the rounding

Here is the optional lower bound in (5). The condition is

```math
 T_\mu=\frac72(1+\mu)+\frac{1-\mu^3}{1-\mu^2}
                 \ne 5\frac{1+\mu^6}{1+\mu^5}.                    \tag{23}
```

It excludes at most finitely many multipliers, since the two rational functions differ at zero. There are actual tables satisfying it, since $`\ell`$ can be varied by (13) with $`j=1`$.

In (19) retain the coefficient of $`t k^2`$ on the right. Equivalently take the coefficient of $`t^3(kt)^2`$ in the difference of (14), first treating $`z=kt`$ as an independent variable. The only contributions to the $`t^3`$ part come from

```math
 \delta z\sum_i U_i^5-\epsilon\sum_i R_4(U_i,U_{i+1}),
 \qquad
      \log(U_i/b_i)+gz U_i=0 .
```

Indeed this is the explicit variation at $`t=0`$ after removing $`t^3`$; all limiting stationary positions are independent of the interpolation. With $`U_a`$ denoting the value for letter a,

```math
 U_a=a-gza^2+\tfrac32g^2 z^2a^3+O(z^3),\qquad
 R_4(U_a,U_{\mu a})
     =K_\mu g a^5 z\{1-g a T_\mu z+O(z^2)\}.
```

Substitution gives the coefficient per alternating pair

```math
           P_2=2\epsilon g^2 K_\mu a^6
                \left(T_\mu-5\frac{1+\mu^6}{1+\mu^5}\right).
```

The extra letter adds a bounded term to this coefficient. All other terms beyond the affine expression in (20) are $`O(t(m+1)(1+k)+ t^2(m+1)(1+k)^3)`$ after accounting also for the seam's $`O(t k^2)`$ when $`m\asymp n`$. This follows by the uniform bivariate Taylor series after the $`t^3`$ division: degree zero vanishes, degree one gives (19), and at degree two only $`z^2`$ has the two powers of k. Thus the error in (20) equals $`t m k^2(P_2+o(1))`$. On (21) the measured value is negligible compared with that scale. This proves (5) under (23), completing Theorem 1. $`\square`$

The construction keeps a genuine difference in the periodic normal form. It is not merely the ambiguity of reversing all trajectories, nor a reparametrization of one table. Even in the stronger version (4) we have constructed small **nonzero** errors; the argument is not an exact isospectrality claim.
