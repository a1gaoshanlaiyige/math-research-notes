# Rotational circles approaching the half-turn need not imply an ellipse
## A pair of local mirrors and a genuine hyperbolic longest chord

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim.*

> **导读**　把椭圆的边界上很短的两段一起换掉。第一段可以自由捏形，第二段由第一段决定：一束从左焦点出发的光，在两段上各弹一次，仍要回到左焦点去。这样留下的是恰在半转处的一条特殊轨道族，**不是**题目要的那一串不变圈。
>
> 真正有用的是，偏离这束光一丁点以后，所见的改动仍只占固定几步，余下漫长的一段完全是椭圆。把这段时间从首返映射里抽出来，它按偏差的对数变化。在每一个缩小的尺度上，都有同样大小的扭转。于是可以找到无理旋转数的不变圈，逐个逼近半转。两段以外不必动，还可以把同样的改动按两轴复制。
>
> 这里不假设焦散凸，也不要求不变圈上轨道全是周期的。等宽曲线给出更容易的现象，已有旧文线索；这一稿着重要排除的解释是「只有靠一整族往返直径才能这样」。构造的桌子宽度不恒定，最长直径只有一条，且是双曲的。

## 1. The question and the result

Bialy and Mironov, [*Integrable Billiards and Related Topics*, ICM 2026, §9.1(3)](https://epubs.siam.org/doi/10.1137/25M1804078) ([preprint](https://arxiv.org/abs/2510.03790)), ask if rotational invariant curves with rotation numbers tending to $`1/2`$ force a plane Birkhoff billiard to be elliptic. Here rotational means a simple essential circle in the phase cylinder, as in their introduction and §2. We take the sequence strictly below $`1/2`$ and the dynamics on each circle topologically conjugate to a rotation. We do **not** ask for a foliation, for periodicity, or for convex caustics. With convex caustics there is the rigidity theorem of Innami; see also [Arnold and Bialy](https://arxiv.org/abs/1708.04280).

**Theorem.** Fix any noncircular ellipse. In every $`C^\infty`$ neighborhood of it there are strictly positively curved $`C^\infty`$ nonellipses with the following properties.

* The longest chord is unique and unchanged, as is the table near both endpoints. The chord gives a hyperbolic two-cycle.
* For all sufficiently large integers $`n`$ there are rotational invariant circles with rotation numbers
```math
 \rho_{n,\alpha}=\frac{n-\alpha}{1+2(n-\alpha)}
             =\frac12-\frac{1}{2[1+2(n-\alpha)]}.                    \tag{1}
```
Here $`\alpha`$ can be fixed in advance, for instance $`(\sqrt5-1)/2`$. More generally one and the same table works for all $`\alpha\in(0,1)`$ with $`\inf_{q\ge1,\,p\in\mathbb Z}q|q\alpha-p|\ge\Gamma`$, for any prescribed $`\Gamma>0`$ (with a nonempty set).
* The table can be chosen with both axis symmetries, or with **no** nonidentity Euclidean symmetry. In the latter case only two arbitrarily short boundary arcs need be edited. In either case there is a free choice of a small smooth bump.

The uniform assertion includes uncountably many rotation numbers for suitable $`\Gamma`$, by taking continued fractions with digits 1 and 2. There is no claim of positive measure for this set of numbers. The numbers are irrational and approach $`1/2`$ from below. These are not real analytic deformations: agreement on open arcs is part of the construction.

**Scope in relation to earlier work.** There is a simpler, different reason for a negative answer to the literal question. Gutkin and Katok [§3.2, p. 130](https://doi.org/10.1007/BF02100183) pointed to the scenario near the equator of a table of constant width. The [withdrawal notice for Ferreira, Kamphorst and Pinto-de-Carvalho](https://arxiv.org/abs/1208.0511) explicitly distinguishes the constant-width argument from the error in the symmetric case. We give an independent short verification in §7, so we need not use the withdrawn paper as a theorem. Constant width allows even real analytic examples, but gives a whole circle of two-periodic points, not the mechanism of our theorem.

[Baranzini](https://arxiv.org/abs/2508.08990) constructs singular invariant curves of rotation number $`1/2`$ itself. What is needed here is accumulation by **other** circles. For accumulation at separatrices via a rescaled twist map compare [Katok and Krikorian](https://arxiv.org/abs/2109.10137). Rather than apply a global separatrix theorem we compute the return directly, including the change of sides and the passage back to the original billiard. No linearization hypothesis at the saddle is needed.

## 2. A clock calibrated in single reflections

Normalize the ellipse and introduce notation:
```math
 X(\phi)=(\cos\phi,b\sin\phi),\quad 0<b<1,\quad
 e=\sqrt{1-b^2},\quad A=\operatorname{arctanh} e,\quad f_\pm=(\pm e,0).
```
For a positively oriented boundary parametrization use outgoing unit velocity $`v`$ and momentum $`p=v\cdot X_\phi`$. Write $`F`$ for the billiard map, $`F_0`$ for the original one. Its natural lift has $`0<\phi'-\phi<2\pi`$. The differential of the chord length on its graph is $`-p\,d\phi+p'\,d\phi'`$, so it preserves $`d\phi\wedge dp`$. We keep the original parameter on unchanged arcs.

Set $`D(\phi)=1-e^2\cos^2\phi`$. For the ellipse, $`\lambda^2=D(\phi)-p^2`$ is invariant. Indeed for either endpoint of a chord the expression is
```math
 \frac{b^2\sin^2((\phi'-\phi)/2)}{D((\phi'+\phi)/2)},
```
by squaring the determinant of the unit chord and the boundary derivative. Put $`z=1-e^2/(1-\lambda^2)`$. We use $`z>0`$ small and the positive graph
```math
 p=\frac{e}{\sqrt{1-z}}\sqrt{1-(1-z)\cos^2\phi},\qquad
 u=\int_{-\pi/2}^\phi\frac{dt}{\sqrt{1-(1-z)\cos^2 t}} .           \tag{2}
```
The graph maps to itself: the image cannot change sign and the sign is positive at the sample starting at $`-\pi/2`$, by continuity from the focal ray described below. Write $`K(m)=\int_0^{\pi/2}(1-m\sin^2t)^{-1/2}dt`$ with argument the parameter. Increasing $`\phi`$ by $`\pi`$ adds $`2K(1-z)`$ to $`u`$. Since
```math
 d\phi\wedge dp=\frac{e}{2(1-z)^{3/2}}\,du\wedge dz ,
```
the billiard lift **minus the antipodal shift** translates $`u`$ by a function of $`z`$ alone, denoted $`-L(z)`$.

At $`z=0`$ the lower half $`-\pi<\phi<0`$ is
```math
 X=(\tanh u,-b\operatorname{sech}u).
```
The incoming ray from $`f_-`$ goes to $`f_+`$ by reflection: the projection on $`X_\phi`$ of either unit direction is $`-e\sin\phi`$. At $`u=0`$ the next collision is $`(2e/(1+e^2), b(1-e^2)/(1+e^2))`$, the antipode of the point at $`u=-2A`$. Reflection there gives the positive branch again. Thus $`L(0)=2A`$; evaluating at this sample also proves that $`L`$ is real analytic at zero, since the flight is transverse and the two integrals for the reduced displacement stay off the tips. Taking limits at any bounded $`u`$ proves the same translation rule on the focal branch. As $`u\to+\infty`$, the distance to the right tip in boundary parameter is asymptotic to $`2\exp(-u)`$. The square of the map has multiplier $`\exp(4A)`$ along this branch at the tip; area preservation gives the reciprocal, proving hyperbolicity.

Use the clock and transverse variable
```math
 s=6-u/L(z),\qquad
 h=\int_0^z\frac{e L(v)}{2(1-v)^{3/2}}\,dv,\qquad
 P(h)=\frac{2K(1-z)}{L(z)} .                                      \tag{3}
```
The origin shift 6 just leaves space for reflection in the axes. Denote (2) at $`(s,h)`$ by $`\chi_0(s,h)`$ and its antipode by $`\chi_1(s,h)`$, i.e. add $`\pi`$ to $`\phi`$ and keep $`p`$. Subscripts on points are read modulo 2. On every fixed finite interval of $`s`$ these are analytic charts down to and through $`h=0`$, with area form $`-ds\wedge dh`$. For positive $`h`$ they give the whole graph with rules
```math
 F_0\chi_j(s,h)=\chi_{j+1}(s+1,h),\qquad
 \phi(s+P(h),h)=\phi(s,h)-\pi,                                    \tag{4}
```
where $`\phi(s,h)`$ is the lifted angle of $`\chi_0`$. It decreases strictly in $`s`$. The lift of the first rule sends $`\phi(s,h)+j\pi`$ to $`\phi(s+1,h)+(j+1)\pi`$, since $`P>1`$. Thus $`[0,P)`$ on the two sheets parametrizes the graph without overlap.

Finally, with a constant $`c`$ depending only on the ellipse,
```math
 P(h)=\frac1{2A}\log(1/h)+c+O(h|\log h|).                           \tag{5}
```
The remainder satisfies the same bound under every fixed number of $`h\partial_h`$ derivatives. This follows from the convergent log expansion [DLMF 19.12.1, 3](https://dlmf.nist.gov/19.12), complementary modulus $`\sqrt z`$, and $`h'(0)=eA>0`$ in (3).

## 3. Changing two mirrors without breaking the passage

Write $`X_0(s)`$ for the boundary point of $`\chi_0(s,0)`$ and $`X_1(s)=-X_0(s)`$. These parametrize the lower and upper halves, respectively. Put $`I=(1/5,2/5)`$. For $`r\in\overline I`$ choose an arbitrary nonzero smooth normal bump compactly supported in $`I`$, with small amplitude $`\tau`$, on the arc
```math
 X_0(8+r)\quad\longrightarrow\quad B(r).
```
The parameter on this arc is still $`8+r`$. Reflect the incoming unit vector from $`f_-`$ at $`B(r)`$ in its tangent line and call the result $`v(r)`$. Determine the second arc $`C(r)`$ by
```math
 C=B+\ell v,\qquad |B-f_-|+\ell+|C-f_-|=4.                         \tag{6}
```
At zero amplitude the second arc is $`X_1(9+r)`$: the middle chord passes through $`f_+`$ and the two sums of distances to the foci are 2 each. The derivative in $`\ell`$ of the sum in (6) is $`1+v\cdot(C-f_-)/|C-f_-|>0`$ at this configuration. Equality to zero would mean that the middle chord points from $`B`$ through $`f_-`$, impossible since it passes through $`f_+`$ and $`B`$ is off the axis. We therefore get a positive length and a smooth second arc close in every fixed norm to the old one, identical to it near the ends. Label the arc by its old parameter $`9+r`$.

Differentiating (6) gives
```math
 \left(\frac{B-f_-}{|B-f_-|}-v\right)\cdot B'
 +\left(v-\frac{f_--C}{|f_--C|}\right)\cdot C'=0 .
```
The first term is zero by construction. The second says the tangential velocities agree at $`C`$; the normal signs are opposite by continuity and transversality. Hence the ray exits exactly towards $`f_-`$. This is a two-reflection identity for a full interval of incoming rays, not a match at one orbit.

The new table is $`C^\infty`$, simple and strictly positively curved by smallness. Both foci remain interior. There is no extra intersection of any of the actual flight segments with the boundary, by strict convexity. The two edits are supported away from the tips, so for small amplitude all other points are still strictly inside the unit disk. This proves uniqueness of the longest chord. Agreement on open arcs rules out any other ellipse, and the nonzero first bump rules out the original one.

We may use the single pair by itself. Any symmetry would have to preserve the unordered pair of diameter endpoints, so be an axis reflection or a half-turn if nontrivial. The images of these two arc windows under the three possible symmetries are disjoint from them: the half-turn changes the sheet and the reflections change $`s`$ to $`12-s`$ on the appropriate sheet. Thus no nonidentity symmetry remains. Alternatively insert the three images as well; the four pairs have disjoint windows and yield both axis symmetries. The axis reflections reverse the orientation, so for (4) we use their **time reversals**. In the reflected windows the first hit is at $`3-r=2+(1-r)`$ and the second at $`4-r=3+(1-r)`$, on opposite sheets. They have the same exact refocusing property, with the foci interchanged if required. All labels of the arcs refer to their ellipse parameters, also after the changes.

**Passage lemma.** Start at either $`\chi_j(s,0)`$, $`0\le s\le1`$. After $`N=12`$ steps the outgoing state is
```math
 F^N\chi_j(s,0)=\chi_{j+N}(N+T_j(s,0),0),                          \tag{7}
```
where $`T_j`$ is close to the identity and equals it near the ends.

To check this, first let $`s\in I`$. The original orbit has its two possible affected impacts at steps 8 and 9. Either both windows along this ray are untouched or the corresponding pair was inserted. In the latter case the preceding impact sends the ray through the prescribed focus. The map from $`r`$ on the first new arc to direction from that focus is a diffeomorphism onto the old interval of directions: this was true on the original arc by strict convexity with the focus interior, and the endpoints are fixed. Thus the ray hits precisely the first arc, then the paired point of the second by (6). It leaves through the prescribed focus and reaches the original arc at step 10 at a possibly changed phase $`s'\in I`$. Indeed the same direction-interval argument applies to the second arc viewed from that focus, and propagation beyond the focus is on an untouched arc. By reflection at step 10 the outgoing state is the original positive focal state at that new phase. All earlier and later steps in this passage are free. For $`s\in1-I`$ the identical argument applies at steps 2 and 3, if the reflected pair is present; its output phase remains in $`1-I`$ and cannot meet the windows at steps 8 and 9. All other phases pass freely. The pairing of windows is necessary here: a free ray meeting a second window would already have met the matching first one. Smooth dependence of the finitely many transverse flights gives the asserted closeness.

## 4. A section that remembers the physical side

On compact clock slabs near $`s\in[0,1]`$ and $`N+[0,1]`$ the boundary is unaltered. By (7), transversality, and (3), for sufficiently small $`|h|`$ we can write
```math
 F^N\chi_j(s,h)
 =\chi_{j+N}(N+T_j(s,h), H_j(s,h)).                               \tag{8}
```
The targets are smooth and have these properties:
```math
 \begin{split}
 &dT_j\wedge dH_j=ds\wedge dh,\qquad H_j(s,0)=0,\\
 & T_j=s+O(\tau),\qquad H_j=h(1+O(\tau)).
 \end{split}                                                       \tag{9}
```
All estimates on the correction functions hold in each fixed smooth norm; for the quotient by $`h`$ use the integral of the $`h`$ derivative. Throughout, $`\tau`$ scales a fixed bump, and estimates can equivalently be enforced by sufficient smallness of finitely many derivatives of the edit. Near $`s=0,1`$ the map $`(T_j,H_j)`$ is **exactly** the identity throughout a small collar: all the finitely many free positions there miss the closed edit windows. In particular $`T_j`$ maps $`[0,1)`$ into itself, and $`H_j>0`$ for $`h>0`$.

Use the two half-open sections $`0\le s<1`$ on sheets 0 and 1. They are actual subsets of the collision cylinder, not a continuous loop. For their **induced** dynamics use the circle of length 2, with real coordinate $`x=j+s`$, $`j=\lfloor x\rfloor`$ and $`s\in[0,1)`$. Set
```math
 T(x,h)=j+T_j(s,h),\qquad H(x,h)=H_j(s,h),
 \qquad g(x,h)=T(x,h)-P(H(x,h))+1.                                 \tag{10}
```
The target map $`(T,H)`$ glues smoothly, $`T(x+2,h)=T(x,h)+2`$, and $`H`$ is 2-periodic. On a sufficiently small positive collar, the induced return, reduced modulo 2, is
```math
 R(x,h)=(g(x,h),H(x,h)),\qquad
 m(x,h)=1+\lfloor x\rfloor-\lfloor g(x,h)\rfloor                  \tag{11}
```
where $`m`$ counts **single** collisions to the next section.

Here is the verification. Choose the collar small enough that $`P>N+4`$ before and after passage. Following (8), the orbit runs on the unchanged ellipse until the first integer $`m`$ with $`m+T_j(s,h)\ge P(H)`$. Indeed the boundary positions of all edits, in the free clock at any sufficiently small positive $`H`$, lie strictly inside the strips $`(2,3),(3,4),(8,9),(9,10)`$ on the corresponding sheets. This follows from (2)–(4) and compact containment at zero, using the old angular labels. None can occur on the remaining free segment $`[N,P(H)+1)`$ by (4); strict convexity makes every indicated chord a true flight. There is no intervening hit of the section: at step 1 the clock is exactly $`1+s`$ and free; steps 2 through $`N`$ stay clear by compact separation and finite-time continuity; later steps before $`m`$ have free clock less than $`P`$ and at least $`N`$. One may take the actual sections with a slightly larger height bound than the starting collar so the endpoint is included. The return has phase $`m+T_j-P(H)`$ in $`[0,1)`$, and sheet $`j+m-1`$ by (4). These are exactly the fractional part and integer parity of (10). The elapsed time is as in (11). The added 1 in (10) implements the change of sheets on passing through a half-turn in clock space.

The return has the essential circle intersection property on every sufficiently small closed subannulus. To see this, $`(T,H)`$ is an area-preserving embedding of a full collar including its bottom (use (9), or the uniform derivative bound on its difference from the identity on the universal cover). It preserves the bottom. Thus it preserves the area strictly below each essential simple loop. The shear $`(T,H)\mapsto(T-P(H)+1,H)`$ preserves area and that lower component as a side, even though the shear need not extend to zero: it is a diffeomorphism on the open cylinder near zero, preserving each level, and a full sufficiently low band stays below the image. Hence a disjoint image, which would be strictly nested and leave an intervening open region of positive area, is impossible. This proof works for nonsmooth loops as well.

## 5. A fixed-size twist on every small scale

We spell out the invariant curve input. Use Herman's theorem in [Lazzarini, Marco and Sauzin, §3.6, p. 68 of the PDF](https://arxiv.org/pdf/1507.02050#page=68) (their reference to Herman, VII.11.3 and VII.11.11.A.1). For angles in $`\mathbb R/\mathbb Z`$, fix a band $`|r|\le d`$ and a constant type bound $`\Gamma>0`$. An embedding with the essential circle intersection property, of the form
```math
 (t,r)\ \longmapsto\ (t+\alpha+r,\,r+\psi(t,r)),
```
has an invariant graph in $`W^{3,2}`$ with induced orientation-preserving circle diffeomorphism of rotation number $`\alpha`$ if $`\psi`$ is sufficiently $`C^4`$ small and $`\inf q|q\alpha-p|\ge\Gamma`$ as above. We use the theorem for $`d<1/4`$, so the lift rotation number is also unambiguous. The smallness may be uniform in $`\alpha`$ by taking a smaller common $`\Gamma`$ if needed, with $`d/\Gamma\ge0.123`$. The induced map is $`C^2`$ by the one-dimensional Sobolev embedding, since its lift is $`t+\alpha`$ plus the graph function. Thus it is conjugate to the irrational rotation by Denjoy's theorem.

We use the following immediate version. If a smooth map on $`|y|\le 3d`$ is $`C^5`$ close to $`(t+\alpha+y,y)`$ and has the intersection property, change only the vertical coordinate to $`r=t'-t-\alpha`$ with a chosen lift of the first component. This is $`C^5`$ close to $`y`$, so the change and inverse are defined as required for input $`|r|\le d`$ and its image. Conjugation gives the displayed exact first component and a sufficiently small correction in the second. Intersection is preserved by conjugation. Transforming back retains a graph since $`t`$ was unchanged. This also explains why no specific area density in the rescaled coordinates needs to be prescribed.

For all large integers $`n`$, choose the unique small $`\delta>0`$ with
```math
 P(\delta)=1+2(n-\alpha).
```
This is possible uniformly in $`\alpha`$ by (5). In (11) put
```math
 t=x/2,\qquad h=\delta\exp(4Ay).
```
On $`|y|\le3d`$, (5) and (9) give
```math
 P(H)=1+2(n-\alpha)-2y+O(|\tau|+\delta|\log\delta|),\qquad
 \frac1{4A}\log(H/\delta)=y+O(|\tau|).
```
These estimates hold with five derivatives in $`(t,y)`$. In particular a change of transverse height **proportional** to $`h`$ does not cost a factor of $`n`$: in the leading term it contributes just $`\log(H/h)`$. By (10), dividing the first output by 2 and adding the integer $`n`$ produces precisely the lift
```math
 (t+\alpha+y,\ y)+O_{C^5}(|\tau|+\delta|\log\delta|).
```
First choose a sufficiently small nonzero edit, then take $`n`$ large. Herman's theorem as just described gives an invariant graph $`h=\gamma(x)>0`$, with $`\gamma(x+2)=\gamma(x)`$. On it write
```math
 g(x)=g(x,\gamma(x)),\qquad H(x,\gamma(x))=\gamma(g(x)).
```
The lift $`g`$ is strictly increasing, and there is an increasing homeomorphism $`D`$ of the real line with
```math
 D(x+2)=D(x)+2,\qquad D(g(x))=D(x)-2(n-\alpha).                   \tag{12}
```
The factor 2 and removal of the integer $`n`$ in (12) are important for the physical rotation number.

## 6. Crossing the seams: why the physical circle is essential

An invariant graph for the return does not by itself justify a claim about embedded circles for the original billiard. We give the lifting argument on the full cylinder, without quotienting by any symmetry of the table.

Let $`Z(x)=\chi_j(s,\gamma(x))`$ with $`j=\lfloor x\rfloor`$, $`s=x-j`$. This is a discontinuous section parametrization with period 2, injective modulo 2. By (11),
```math
 F^{m(x)} Z(x)=Z(g(x)),\qquad m(x)=1+\lfloor x\rfloor-\lfloor g(x)\rfloor.
                                                                    \tag{13}
```
There are no other hits in the intervening positive times. Define
```math
 \Theta(x)=F^{\lfloor x\rfloor}Z(x),\qquad B(x)=g^2(x)-2,           \tag{14}
```
where powers, including $`g^2`$, denote iteration. The map $`\Theta`$ is continuous at each integer $`j`$: $`F\chi_j(0,h)=\chi_{j-1}(1,h)`$ on the cylinder by the free first step, and the heights agree at the seam. Directly,
```math
 \Theta(g(x))=F\Theta(x),\qquad
 \Theta(x+2)=F^2\Theta(x),\qquad \Theta(B(x))=\Theta(x).            \tag{15}
```
By (12), $`B`$ is conjugate to translation by $`-4(n-\alpha)-2`$. The quotient of the real line by $`B`$ is a circle.

No further identifications occur. If $`\Theta(x)=\Theta(y)`$, interchange $`x,y`$ so that $`j=\lfloor x\rfloor\ge k=\lfloor y\rfloor`$. Then $`F^{j-k} Z(x)=Z(y)`$. By first return there is an integer $`a\ge0`$ with $`y=g^a(x)+2l`$ for some integer $`l`$, and by summing (13)
```math
 j-k=a+j-\lfloor g^a(x)\rfloor .
```
Since $`k=\lfloor g^a(x)\rfloor+2l`$, this forces $`2l=-a`$, giving $`y=B^{a/2}(x)`$. Consequently (14) induces an embedding, invariant by (15).

To compute its winding, let $`\mathcal D`$ add $`2\pi`$ to the boundary parameter on the universal cover. Use the lift $`\widetilde Z(x)`$ with angular coordinate $`\phi(s,\gamma(x))+j\pi`$ and write
```math
 \widetilde\Theta(x)=\mathcal D^{-j}\widetilde F^j\widetilde Z(x).
```
This is continuous: at an integer the first-step formula for the right-hand section has angle $`\phi(1,h)+(j+1)\pi`$, just one full turn above the left section. At a return the lifted terminal angle is
```math
 \phi(\{g(x)\},\gamma(g(x)))+(j+m(x)-1)\pi.
```
In fact at step $`N`$ the lift has angle $`\phi(N+T_j,H)+(j+N)\pi`$ by (8), with that integer choice fixed by continuity from zero edit; then (4) subtracts one half-turn at passage. Comparing to $`\widetilde Z(g(x))`$ and using (13) gives
```math
 \begin{split}
 \widetilde F^{m(x)}\widetilde Z(x)&=\mathcal D^{m(x)-1}\widetilde Z(g(x)),\\
 \widetilde\Theta(g(x))&=\widetilde F\widetilde\Theta(x),\\
 \widetilde\Theta(x+2)&=\mathcal D^{-1}\widetilde F^2\widetilde\Theta(x),\\
 \widetilde\Theta(B(x))&=\mathcal D\,\widetilde\Theta(x).
 \end{split}                                                       \tag{16}
```
Thus the embedded circle winds once, the last line specifying its positive deck direction. In the coordinate $`-D(x)/(4(n-\alpha)+2)`$ this deck change adds 1 and the physical map adds $`2(n-\alpha)/(4(n-\alpha)+2)`$ by (12) and (16). This proves (1) with the usual billiard lift. The construction works for the two-mirror table alone or for the doubly symmetric table. This finishes the theorem.

## 7. For comparison: the constant-width mechanism

Here is a second proof of failure of the bare implication, not needed for the theorem. It also explains why one should distinguish a hyperbolic diameter from a full circle of diameters.

Take any smooth positively curved table of constant width, with outward normal parameter $`t\in\mathbb R/\mathbb Z`$ measured in turns and momentum the projection on $`X_t`$. Opposite normals are joined by the normal chord: if $`h`$ is the support function in radians, $`h(\theta)+h(\theta+\pi)`$ is constant and the derivatives cancel. Thus $`F(t,0)=(t+1/2,0)`$. At this circle the derivative is triangular with diagonal entries 1 by area preservation. The upper right entry is strictly negative since it is minus the reciprocal of the mixed chord derivative, which at a normal chord is $`|X_t(t)|\,|X_t(t+1/2)|`$ divided by the width. Consequently the lift of $`F^2`$ minus one turn has first component $`t-a(t)p+O(p^2)`$ with $`a>0`$. Let
```math
 c=\int_0^1 a(v)^{-1/2}dv,\quad
 u=c^{-1}\int_0^t a(v)^{-1/2}dv,\quad J=p/(du/dt).
```
In these area coordinates the same reduced lift reads
```math
 (u-c^{-2}J+O(J^2),\ J+O(J^3)).
```
Indeed constancy of the linear shear forces the quadratic coefficient of the second component to vanish by the Jacobian identity.

Fix $`0<\alpha<1`$ of constant type. Put $`J=c^2(\alpha-y)/m`$ for a large positive integer $`m`$. A step of the reduced square becomes
```math
 (u+(-\alpha+y)/m,\ y)+O_{C^5}(m^{-2})
```
on a fixed bounded band, and the $`m`$-th iterate differs from $`(u-\alpha+y,y)`$ by $`O_{C^5}(m^{-1})`$ on a smaller fixed band. For clarity, heights drift by $`O(1/m)`$ in these $`m`$ steps; first derivatives are bounded by products of $`1+O(1/m)`$, and successively higher derivatives remain bounded by the chain rule since the nonlinear terms have size $`O_{C^5}(m^{-2})`$. Telescoping against the affine shear now gives the asserted error, including derivatives.

The original billiard and its iterates have the essential circle intersection property by finite invariant area and preservation of the cylinder ends. Apply §5 with $`-\alpha`$ and $`d<\alpha/4`$. The invariant graph for $`F^{2m}`$ has minimal dynamics, and $`F`$ sends it to another $`F^{2m}`$-invariant circle that intersects it. The closed invariant intersection is the entire first circle by minimality; hence $`F`$ preserves that circle too. Its rotation number with the physical lift is $`(m-\alpha)/(2m)`$ by the subtracted turns. Thus one can already take a real analytic table such as $`h(\theta)=1+\tau\cos 3\theta`$, $`0<|\tau|<1/8`$, which has width 2 and $`h+h''>0`$ but is not an ellipse. This argument does not supply the nonconstant-width examples of §§2–6, or real analytic examples with the hyperbolic diameter of the theorem.
