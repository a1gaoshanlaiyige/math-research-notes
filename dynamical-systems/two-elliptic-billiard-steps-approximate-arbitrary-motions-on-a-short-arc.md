# Two elliptic billiard steps approximate arbitrary motions on a short arc
## A projective obstruction for every pair, including two finite orders

*Research draft. Not externally refereed or formally verified. The geometric inputs are §2 of [Every distinct pair of elliptic billiard clocks expands and acts minimally](every-distinct-pair-of-elliptic-billiard-clocks-expands-and-acts-minimally.md) ([M]) and classical Jacobi function identities. To pass from the projective obstruction to local approximation for arbitrary pairs we invoke [Deroin, Proposition 10.1](https://arxiv.org/pdf/1811.10298#page=12). We make no priority claim.*

> **导读**　固定一张非圆椭圆，只许在两种不同的转数中挑选下一步。每一步都从当前点按相应的椭圆焦散线重新出发。哪怕两种走法各自都只能走出有限多个点，选好共同指令，也能把一整段弧近似地变成你指定的形状，连各阶导数也能一起逼近。限制是起点弧、目标弧都短于半圈，方向不能翻转。这是同一串指令对整段弧生效，不是给每个点分别安排路径。
>
> 关键在于排除两种走法暗中共用一个射影坐标系。把两个相位都延到复矩形顶边，那里有一次折叠。折叠会制造一个系数为 $`3/8`$ 的二阶极点，而两次反射逼迫极点成串聚集，和同一位置应有的亚纯性相矛盾。

### 1. The approximation theorem

Take a Euclidean ellipse with semiaxes $`1,b`$, $`0<b<1`$. Use its outward normal angle $`\theta\in\mathbb R/2\pi\mathbb Z`$ with axes at $`0,\pi/2`$. For $`0<\rho<1/2`$, $`T_\rho`$ is the angular step along the elliptic caustic of rotation number $`\rho`$. In particular we use the **vertex** map, not a map on the phase cylinder. Switching steps does not keep the outgoing ray from the previous caustic.

Here are the formulas from [M, (1), (5)]. Put $`L=\pi/2`$ and $`e^2=1-b^2`$. The Jacobi **parameter** $`m\in(0,1)`$ is specified by
```math
 K=K(m),\quad A=(1-2\rho)K,\qquad
 b=\operatorname{dn}(A\mid m),\quad e^2=m\operatorname{sn}^2(A\mid m).
                                                                    \tag{1}
```
Write $`\omega=L/K`$, $`\tau=\omega K(1-m)`$, and use increasing phase $`\xi`$:
```math
 \begin{gathered}
   \xi=\omega u,\qquad
   (\cos\theta,\sin\theta)=
   (b\operatorname{sn}u,-\operatorname{cn}u)/\sqrt{1-e^2\operatorname{sn}^2u},
   \qquad \xi(-\pi/2)=0,\\
   T_\rho=\xi^{-1}R_{2\pi\rho}\xi,\qquad R_\alpha(x)=x+\alpha .
                                                                  \tag{2}
 \end{gathered}
```
Angles and phases have length $`2\pi`$; their coordinate changes commute with the half turn $`R_\pi`$.

Let $`0<\rho_1<\rho_2<1/2`$ and $`T_i=T_{\rho_i}`$. By a word below we mean a composition using just $`T_1,T_2`$, **no inverse steps**. Put
```math
 \mathcal D=\{F\in\operatorname{Diff}_+^\infty(\mathbb R/2\pi\mathbb Z):
                       FR_\pi=R_\pi F\}.
```

**Theorem A.**

1. Let $`I`$ be any compact arc of positive length less than $`\pi`$ and let $`f`$ be a smooth orientation-preserving embedding of a neighborhood of $`I`$, with $`f(I)`$ of length less than $`\pi`$. There are words converging to $`f`$ on $`I`$ with all derivatives.
2. On the full circle each $`F\in\mathcal D`$ can be approximated by words uniformly and in $`W^{1,1}`$, with convergence in the same two senses for their inverses. Derivatives and distances here can be taken on compatible degree-one lifts.
3. If either mark is irrational, the global approximation of every $`F\in\mathcal D`$ holds in $`C^\infty`$.

For instance the first two steps could be the order-four and order-eight steps of marks $`1/4,3/8`$. Applied simultaneously to any finite list of points in a half-open semicircle, the words can approximate arbitrary strictly ordered targets lying in a half-open semicircle, and arbitrary finite jets there with positive first derivatives. Indeed in increasing lifts one can prescribe a positive smooth derivative near each point with the required jets, on sufficiently small neighborhoods. Join through a small positive background and add positive bumps off the neighborhoods to achieve the required integrals between points; then integrate. The half turn forces the corresponding behavior at antipodes.

We do not assert global $`C^1`$ density for two rational marks, or any word-length bound. This concerns the maps themselves, not removal of the logarithmic loss in the joint estimate of [M]. Mere expansion and minimality do **not** suffice: the projective example in [The logarithmic loss is sharp for two finite-order analytic circle maps](the-logarithmic-loss-is-sharp-for-two-finite-order-analytic-circle-maps.md) preserves a projective structure and thus preserves projective cross ratios.

**Theorem B.** There is no common continuous projective connection: no continuous real $`p`$ on the normal-angle circle satisfying
```math
 p=(p\circ T_i)(T_i')^2+\mathcal S T_i \qquad (i=1,2),
 \qquad
 \mathcal S g=\frac{g'''}{g'}-\frac32\left(\frac{g''}{g'}\right)^2 .
                                                                    \tag{3}
```
In particular there is no invariant real analytic projective structure, including structures with holonomy. Indeed the Schwarzians of local developing coordinates agree on overlaps by the chain rule and would give (3). The obstruction in §§2–4 is specific to the clocks and uses no discreteness classification.

### 2. Coordinates for a hypothetical connection

Write $`\Gamma=\langle T_1,T_2\rangle`$ for the **group**, allowing inverses during the proof. It is minimal and expanding by [M, Theorem B]: every orbit is dense and at each point some group element has derivative greater than one. We recall two elementary consequences used here and later.

There is a group element with an attracting hyperbolic fixed point. Indeed, by compactness one can always choose a next step from a finite list of words whose derivative at the current point exceeds a fixed $`\lambda>1`$. Their inverse branches around the resulting image points contract on real intervals of a fixed small radius by a factor at most $`\lambda_0^{-1}`$ with $`1<\lambda_0<\lambda`$. In a long trajectory some two positions with arbitrarily many intervening steps are closer than a quarter of this radius. The intervening inverse word maps the closed half-radius interval at the later position into itself and is a strict contraction. In a real analytic coordinate centered at its fixed point it is $`x\mapsto c x`$, $`0<c<1`$. To see the linearization directly, for a germ $`h(z)=cz+O(z^2)`$ take a disk where $`|h(z)|\le c'|z|`$, $`c<c'<\sqrt c`$. Then $`c^{-n}h^n`$ converges holomorphically there by a geometric telescoping bound, and the limit has derivative one at zero.

If (3) holds, it holds for all words and in all coordinates with the usual transformation $`p_{\rm new}=(p_{\rm old}\circ g)(g')^2+\mathcal Sg`$, where $`g`$ sends the new coordinate to the old. In the linearizing coordinate it reads $`p(x)=c^2p(cx)`$, forcing $`p=0`$ locally. Translating this chart by the group covers the circle by minimality. Thus the hypothetical connection is unique and analytic.

Write $`x=\xi_1`$, $`y=\xi_2=\phi(x)`$ in real phases. By (2) the transition is odd and commutes with the half turn. Both $`R_\pi`$ and reflection about zero in phase one normalize the group: reflection inverts both generators. Uniqueness now implies for the two expressions $`p_i`$ of the connection
```math
 p_i(-z)=p_i(z),\qquad p_i(z+\pi)=p_i(z),\qquad
 p_i(z+2\pi\rho_i)=p_i(z).
                                                                    \tag{4}
```
These initially hold on an open strip about the real line. Both coefficients are real on the line, and
```math
              p_1=(p_2\circ\phi)(\phi')^2+\mathcal S\phi.           \tag{5}
```
Set
```math
             \beta_i=L-\pi\rho_i=\omega_i A_i\in(0,L).
                                                                    \tag{6}
```
In particular $`2\beta_i`$ is a period in (4).

### 3. First reach both full rectangles

From [M, §2] one has $`m_1<m_2`$. Complexify each phase on the rectangle
```math
 \mathcal R_i=\{0<\Re z<L,\ 0<\Im z<\tau_i\},
 \qquad s_i(z)=\operatorname{sn}^2(z/\omega_i\mid m_i).
```
Each $`s_i`$ maps its rectangle conformally onto the upper half-plane, taking the vertices in positive order starting at zero to $`0,1,1/m_i,\infty`$. Indeed it has periods $`\pi,2i\tau_i`$ and degree two on this torus with a double pole at $`i\tau_i`$. Its derivative satisfies
```math
             (s_i')^2=4s_i(1-s_i)(1-m_i s_i)/\omega_i^2 .
```
See [DLMF §22.4](https://dlmf.nist.gov/22.4) and [§22.13](https://dlmf.nist.gov/22.13). The values at the vertices follow from the quarter-period formulas. Evenness, conjugation and the periods make each side real. The derivative has zeros only at the three finite branch vertices modulo periods (degree two, or the displayed identity). Thus each side runs once along its indicated real interval. The inverse image of the real projective line is exhausted by these sides and their reflections: every nonbranch real value already has two preimages. The open rectangle therefore maps into the upper half-plane by the sign at its bottom; properness and absence of interior branching give the assertion.

The equality $`s_2(y)=s_1(x)`$ on the real segment follows from (2) since $`s=\cos^2\theta/(b^2+e^2\cos^2\theta)`$. Continue $`\phi`$ by $`h=s_2^{-1}s_1:\mathcal R_1\to\mathcal R_2`$, and put $`g=h^{-1}`$. In the open rectangle,
```math
       (h')^2=\frac{\omega_2^2}{\omega_1^2}
                 \frac{1-m_1s_1}{1-m_2s_1},\qquad
       \Re h'>0,\quad \Im h'>0,\quad
       \Re g'>0,\quad \Im g'<0 .                                  \tag{7}
```
Indeed the fraction has positive imaginary part and the square root continues the positive real one. On the bottom $`h`$ is strictly convex by (7), so $`h(u)<u`$ for $`0<u<L`$. The open left edge in the first rectangle maps regularly onto the open left edge of the second. The open right edge of the second maps under $`g`$ regularly into the open right edge of the first, since $`1/m_2<1/m_1`$.

**Claim.** Each $`p_i`$ is holomorphic on $`|\Im z|<\tau_i`$.

Let $`\sigma_i`$ be the smaller of $`\tau_i`$ and the supremum of its open holomorphic strip widths (half-heights). If $`\sigma_i<\tau_i`$, there is a point on the upper line not admitting holomorphic continuation from below, by reality, compactness modulo periods and gluing. By (4), in phase one we may arrange its real part in $`[0,L/2]`$, and in phase two in $`[L/2,L]`$. Indeed modulo $`\pi`$ the rotation of angle $`2\pi\rho_i`$ is either dense or of order at least two, and reflection about the imaginary axis is available by reality and evenness.

Put $`Y(u,t)=\Im h(u+it)`$, $`X(v,s)=\Im g(v+is)`$. By (7), both heights increase strictly with their second variables, while $`Y`$ increases and $`X`$ decreases with the first. Consequently
```math
 \begin{array}{ll}
   \sigma_1<\tau_1 &\Longrightarrow\quad \sigma_2\le Y(L/2,\sigma_1)<\tau_2,\\
   \sigma_2<\tau_2 &\Longrightarrow\quad \sigma_1\le X(L/2,\sigma_2)<\tau_1 .
 \end{array}                                                       \tag{8}
```
For example, failure of the first inequality would allow (5) to be continued along a vertical segment to the first singular point and through it, using the regular map $`h`$. The possible left edge is regular as noted above. For the second implication use the inverse identity with $`g`$ and the regular right edge. If both strips fall short, at $`z=L/2+i\sigma_1`$ we have
```math
  \Re h(z)< h(L/2)<L/2,\qquad
  \sigma_1\le X(L/2,\sigma_2)\le X(L/2,\Im h(z))
                  < X(\Re h(z),\Im h(z))=\sigma_1,
```
using (7). This proves the claim. The transition identity now holds on the full open rectangle.

### 4. A fold and two reflections

We work on the upper edges, using real coordinates on those edges and continuation **from below**. Set $`\alpha\in(0,L)`$ by
```math
       \operatorname{sn}(\alpha/\omega_2\mid m_2)=\sqrt{m_1/m_2}.
```
The top of rectangle one maps into the top of rectangle two by
```math
  h(x+i\tau_1)=f(x)+i\tau_2,\qquad
  \operatorname{sn}(f(x)/\omega_2\mid m_2)
     =\sqrt{m_1/m_2}\operatorname{sn}(x/\omega_1\mid m_1).
                                                                    \tag{9}
```
Here $`f:[-L,L]\to[-\alpha,\alpha]`$ is odd increasing, using reflection in the left edge for the negative part. Formula (9) follows from $`s_i(x+i\tau_i)=1/(m_i s_i(x))`$ by [DLMF Table 22.4.3](https://dlmf.nist.gov/22.4#T3). In particular
```math
 \begin{gathered}
       f(\beta_1)=\beta_2,\qquad
       f'(x)^2=\frac{\omega_2^2}{\omega_1^2}
               \frac{m_1(1-s_1(x))}{m_2-m_1s_1(x)},\\
       0<f'(x)<1\quad (|x|<L),\qquad
       f'(x)\ \text{strictly decreases with } |x| .
                                                                    \tag{10}
 \end{gathered}
```
The distinguished equality uses (1), (6): at both $`\beta_i`$, $`\sqrt{m_i}\operatorname{sn}(\beta_i/\omega_i)=e`$. Also $`\omega_2<\omega_1`$ by the defining integral for $`K`$. At $`L`$ the analytic map $`f`$ has a simple critical point and is even about $`L`$, by (9) and the real quarter-period symmetry.

For $`i=1,2`$ write $`P_i(w)=p_i(w+i\tau_i)`$ initially just below the real axis. We use three elementary continuation facts.

* On $`-L<x<L`$ one has
```math
                 P_1=(P_2\circ f)(f')^2+\mathcal S f.              \tag{11}
```
  The transition is regular and sends the lower side to the lower side locally. Thus holomorphic or meromorphic extendibility is equivalent at $`x`$ and $`f(x)`$; a pole on one side is a pole on the other. Real values along a regular interval transfer as well.
* Reflection about $`\beta_i`$ preserves all these properties, since (4) and reality give
```math
                  P_i(2\beta_i-\bar w)=\overline{P_i(w)} .         \tag{12}
```
  Reflection about $`0`$ or $`L`$ works too.
* $`P_2`$ extends holomorphically and is real for $`\alpha<y<L`$, and also on the negative reflected interval. Indeed $`g(y+i\tau_2)`$ lies on the right edge $`L+it`$ with $`0<t<\tau_1`$, by the branch-value ordering in §3. This is a regular continuation of $`g`$ there. The value $`p_1(L+it)`$ is real by (4) and conjugation. The derivative of $`g`$ along this interval is purely imaginary and its Schwarzian is real. The inverse of (5) proves the assertion. At $`y=L`$, $`g`$ is still analytic with a simple critical point: $`s_2`$ branches there but $`s_1`$ is regular at the corresponding point. Hence $`P_2`$ is meromorphic at $`L`$, with a double pole of leading coefficient $`-3/2`$ from the Schwarzian.

The crucial strict inequalities for $`\beta_1<x\le L`$ are
```math
                f(x)< B(x):=2\beta_2-f(2\beta_1-x)<L.              \tag{13}
```
For the first, $`f'(\beta_1+t)<f'(\beta_1-t)`$ for $`0<t<L-\beta_1`$ by (10); integrate. For the second, $`B(x)<\beta_2+x-\beta_1<L`$ since $`f'<1`$ and $`\beta_2<\beta_1`$.

At $`x=L`$ formula (13) puts $`B(L)`$ in $`(\alpha,L)`$. Thus $`P_2`$ is real holomorphic there. Reflect about $`\beta_2`$, use (11) at $`2\beta_1-L\in(-L,L)`$, then reflect about $`\beta_1`$. It follows that **$`P_1`$ is holomorphic and real at and near $`L`$**. Reflection about $`L`$ makes the germ even there. Solve (11) for $`P_2\circ f`$ at the fold. The resulting meromorphic germ is even about $`L`$, so descends to a meromorphic germ at $`\alpha`$: $`f(L+u)=\alpha+c u^2+O(u^4)`$ with $`c\ne0`$, an invertible reparametrization of $`u^2`$. It agrees with the original $`P_2`$ from below by (11) on the regular side. Since $`\mathcal S f(L+u)=-3/(2u^2)+O(1)`$, we obtain
```math
             P_2(y)=\frac{3}{8(y-\alpha)^2}
                               +O((y-\alpha)^{-1}).               \tag{14}
```

**Everywhere meromorphic at the top.** Let $`K_i^*`$ be the closed set modulo $`\pi`$ of top points not admitting meromorphic extension. The endpoints $`L`$ in each chart and $`\pm\alpha`$ in chart two are now excluded. The preceding facts identify $`K_2^*=f(K_1^*)`$ bijectively in $`(-L,L)`$.

If $`\beta_1<x<L`$ belongs to $`K_1^*`$, so does $`2\beta_1-x`$; thus $`B(x)\in K_2^*`$ by reflection. Necessarily $`B(x)<\alpha`$. We may therefore iterate $`x\mapsto f^{-1}(B(x))`$ in $`K_1^*`$, strictly increasing by (13). This is impossible: the limit is at most $`L`$ and by continuity would satisfy $`f(x_\infty)=B(x_\infty)`$. Reflecting, there are no such bad points in $`(2\beta_1-L,L)`$ except possibly $`\beta_1`$.

This interval has length $`2\pi\rho_1`$, exactly a period, and its endpoints are good. Hence $`K_1^*`$ is at most a single rotation orbit modulo $`\pi`$. For an irrational mark, invariance and closedness already make a nonempty such set impossible. Otherwise it is finite. If the sets are finite nonempty, each is invariant under addition of $`2\pi\rho_i`$ modulo $`\pi`$, so
```math
             \sum_{x\in K_1^*}\cos 2x=\sum_{y\in K_2^*}\cos 2y=0 .
```
But $`|f(x)|<|x|`$ for $`0<|x|<L`$, and $`K_1^*`$ cannot consist only of zero. This contradicts the bijection. Thus both sets are empty.

**Accumulation of poles.** By (14) and reflection, $`P_2`$ has a pole at $`2\beta_2-\alpha\in(-\alpha,\beta_2)`$. Pull back and reflect. This gives a pole of $`P_1`$ at
```math
             x_0=2\beta_1-f^{-1}(2\beta_2-\alpha)\in(\beta_1,L),
```
where the upper bound follows from $`B(L)>\alpha`$. Starting at any such pole $`x\in(\beta_1,L)`$, use (11), reflect, pull back, and reflect again to obtain another pole at
```math
             x'=2\beta_1-f^{-1}(2\beta_2-f(x)),\qquad
                         \beta_1<x'<x .                           \tag{15}
```
All transitions are regular: $`2\beta_2-f(x)\in(-\alpha,\beta_2)`$, and the strict bound $`x'<x`$ is precisely (13). Iterating gives distinct poles approaching $`\beta_1`$ by continuity and strictness. This contradicts meromorphic extension there, proving Theorem B. $`\square`$

### 5. Local motions of an expanding analytic group

Here is the passage from Theorem B to approximation. We include the details of the local argument to specify its topology and scope. The use of local flows in this context is classical; see for instance [Nakai](https://www.numdam.org/item/AIF_1994__44_2_569_0/) for holomorphic germs and [Rebelo](https://www.numdam.org/item/ASENS_1999_4_32_4_433_0/) for circle dynamics.

**Lemma.** Let a finitely generated group of orientation-preserving real analytic circle diffeomorphisms act minimally and expansively in the pointwise sense of §2. If it preserves no analytic projective structure, there is an open interval $`U`$ of the circle with the following property. Every smooth increasing embedding of a compact subinterval of $`U`$ into $`U`$, defined with positive derivative on a neighborhood, is a $`C^\infty`$ limit there of group elements.

*Small maps.* By [Deroin, Proposition 10.1 and Definition 6.1](https://arxiv.org/pdf/1811.10298), the group cannot be locally discrete everywhere in the analytic category. Thus on some fixed complex disk there are nonidentity maps $`g_n`$ tending uniformly to the identity, with univalent holomorphic extensions. This is the external classification input; all its hypotheses are included in the lemma.

Choose a real point $`z_0`$ in a smaller disk moved by every $`g_n`$, avoiding a countable union of discrete fixed-point sets. Use near-identity lifts $`g_n(z)=z+a_n(z)`$. On a fixed still smaller closed neighborhood of $`z_0`$ let
```math
     u_n=a_n(z_0),\qquad
     d_n=\max(|u_n|,\sup|a_n'|)\longrightarrow0,\qquad
     r_n=|u_n|/\sqrt{d_n}\longrightarrow0 .
```
As in §2 take a successive expanding word $`F_n`$ at $`z_0`$ stopping the first time its derivative $`D_n`$ reaches $`1/r_n`$. Thus $`1/r_n\le D_n\le C/r_n`$ by finiteness of the list. Near $`z_n=F_n(z_0)`$ its inverse branch has the form
```math
                F_n^{-1}(z_n+w)=z_0+D_n^{-1}B_n(w),\qquad
                B_n(0)=0,\quad B_n'(0)=1 .                        \tag{16}
```
The functions $`B_n`$ are uniformly bounded and have derivatives uniformly near one on a fixed small complex disk. Indeed the individual inverse steps contract by a common factor less than one on fixed-radius disks centered at each successive image, by finiteness and the derivative margin. The variation of the log derivative of their composition from the center is bounded by $`C_0|w|`$ by summing those contraction factors; take the radius small. Thus along a subsequence $`z_n\to z_*`$ and $`B_n\to B`$ holomorphically on a smaller disk, with $`B'`$ nonvanishing.

On a smaller disk centered as in (16), the germ of $`F_n g_n F_n^{-1}`$ in the $`w`$ coordinate is
```math
       B_n^{-1}\big(B_n(w)+D_n a_n(z_0+D_n^{-1}B_n(w))\big).
```
These local inverses exist uniformly away from the disk boundary by the derivative bound. The increment inside the inverse is $`D_n u_n+O(d_n)`$, and $`|D_n u_n|\asymp\sqrt{d_n}`$. The conjugates therefore have the form
```math
    z\longmapsto z+\epsilon_n\big(V(z)+o(1)\big),\qquad
    \epsilon_n=D_n u_n,\quad V(z)=1/B'(z-z_*),                    \tag{17}
```
uniformly on a fixed complex neighborhood of $`z_*`$. In particular all real derivatives converge in the normalized increment on smaller intervals. Taking inverses if necessary and iterating for $`\lfloor t/|\epsilon_n|\rfloor`$ steps yields the flow of a nowhere zero analytic vector field locally in the $`C^\infty`$ closure.

*Flow conventions.* On an open interval call a field available if its local time maps can be approximated in $`C^\infty`$ by group elements on compact subintervals whose trajectories up to that time stay in the interval. We take smooth fields, and speak of analytic available germs when the field is analytic on some such neighborhood. Availability passes to restrictions, group pushforwards, scalar multiples, sums, Lie brackets and smooth limits on compact subsets. To spell out the limiting argument, compositions and inversion on smaller images preserve local approximation by the chain rule. An increment $`\mathrm{id}+sV+o(s)`$ in every fixed $`C^k`$ gives the time map in the limit of bounded-time Euler products: the corresponding maps on position and the first $`k`$ derivatives have expansion $`\mathrm{id}+sV^{[k]}+o(s)`$ on compact jet sets, with $`V^{[k]}`$ the smooth prolonged field by the chain rule. Comparison with its flow and the discrete Gronwall inequality give error $`o(1)`$ on compact flow tubes, also ensuring the approximants stay in a slightly larger tube. This applies to (17), to split steps for sums, and to the four-flow commutator with step $`\sqrt s`$, whose expansion by Taylor's formula is $`\mathrm{id}\pm s[V,W]+O(s^{3/2})`$. Longer times staying inside are obtained by subdivision. The same jet comparison gives continuity under smooth limits of fields and approximation by freezing a smooth time-dependent field on short time steps. In a finite composition the local factors are approximated individually with arbitrary accuracy on slightly larger compact subsets; diagonalization in the derivative order gives a single sequence.

*Polynomial fields or projective charts.* By minimality every point has a nonvanishing analytic available germ. Take a fixed point as in §2 and a linearizing interval $`U`$ centered at zero, with the contracting group element $`x\mapsto c x`$ there. If an analytic available germ at zero starts with $`a x^k\partial_x`$, $`a\ne0`$, then $`x^k\partial_x`$ is available **on all of $`U`$**: pull the field back by the $`n`$th contraction iterate and divide by $`a c^{n(k-1)}`$. The resulting coefficients converge on compact subsets with all derivatives, and the image of $`U`$ eventually lies in the original neighborhood. In particular $`\partial_x`$ is available.

If any such germ has order at least three, successive brackets with $`\partial_x`$ give monomials through degree three. Brackets of the quadratic with powers of degree $`j\ge3`$ give the next powers since
```math
            [x^2\partial_x,x^j\partial_x]=(j-2)x^{j+1}\partial_x .
```
All smooth fields on $`U`$ are then available by polynomial approximation (approximate the highest desired derivative and integrate with matching initial data on a compact exhaustion). To realize an increasing embedding $`f`$ on a compact subinterval, interpolate $`f_t(x)=(1-t)x+tf(x)`$ in the chart. Its velocity $`\partial_t f_t\circ f_t^{-1}`$ is smooth near the compact family of image intervals and can be smoothly cut off within $`U`$ without changing these trajectories. Time freezing gives the lemma.

Otherwise analytic available germs at zero form precisely the polynomials of degree at most $`d`$ for some $`d=0,1,2`$: they contain the monomials down from the highest possible order by extraction and brackets, and subtraction of the Taylor polynomial can leave no nonzero higher-order germ. At every point of the group orbit of zero lying in $`U`$ this space has the same dimension by group pushforward, hence is again spanned by the same polynomial fields. Thus if a group element $`g`$ maps a point of that orbit in $`U`$ back into $`U`$, it preserves this polynomial germ space at the corresponding points. In the coordinate $`y=g(x)`$, for $`d=0,1`$ this forces $`g`$ affine: for $`d=1`$, $`g'`$ and $`x g'`$ are independent affine polynomials in $`y`$, so $`x`$ is fractional linear in $`y`$, and $`g'`$ as a function of $`y`$ must also be a constant times the square of the denominator of that fraction. For $`d=2`$ write $`g',xg',x^2g'`$ as polynomials $`A,B,C`$ in $`y`$. They are independent, of degrees at most two and $`B^2=AC`$. If $`B/A=P/Q`$ in lowest terms then $`A=H Q^2`$, $`B=H PQ`$, $`C=H P^2`$ with $`H`$ polynomial. It follows that $`P,Q`$ have degree at most one; thus $`g`$ is projective.

Density of the orbit now gives vanishing Schwarzian for all such changes on every open overlap $`U\cap g^{-1}U`$. The translates of $`U`$ with their transported charts define an invariant analytic projective structure, a contradiction. This proves the lemma. $`\square`$

### 6. From the local lemma to arbitrary short arcs

The group $`\Gamma`$ meets the hypotheses of the lemma by [M, Theorem B] and Theorem B here. It remains to fit arcs into the interval $`U`$. We give the argument because density of individual orbits by itself would not justify doing this simultaneously.

Work first modulo $`\pi`$, in the real $`x`$ coordinate. **Every nontrivial proper arc can be lengthened by a group element.** This is the maximum-gap calculation in [M, §2], with no need to assume the arc is a complementary gap. In detail, $`\phi'`$ strictly increases with $`d(x)=\operatorname{dist}(x,\pi\mathbb Z)`$, and
```math
                     \phi(\beta_1)>\beta_2,                        \tag{18}
```
on the **bottom** edge by [M, (7)], unlike the equality in (10) at the top. One can rotate the midpoint of the arc of length $`l\in(0,\pi)`$ by a power of $`T_1`$ to $`x`$ with $`d(x)\ge\beta_1`$. On switching to phase two the lifted midpoint becomes $`(\phi(x+l/2)+\phi(x-l/2))/2`$, at distance at least $`\phi(d(x))`$ from $`\pi\mathbb Z`$. Indeed by reflection take $`x\in[0,L]`$; the new midpoint is in $`[0,L]`$ by monotonicity with fixed endpoints, and is at least $`\phi(x)`$ by integrating $`\phi'(x+t)\ge\phi'(x-t)`$ for $`0\le t\le l/2`$. The latter inequality follows from $`\sin^2(x+t)-\sin^2(x-t)=\sin(2x)\sin(2t)\ge0`$.

Now a power of $`T_2`$ brings the phase-two midpoint to distance at most $`\beta_2`$. Both assertions on rotations follow by density or the half-mesh estimates of [M, §2]. This strictly reduces the midpoint distance in phase two while fixing the phase-two length $`l'\in(0,\pi)`$. On returning to phase one the length increases strictly: the function $`\phi^{-1}(y+l'/2)-\phi^{-1}(y-l'/2)`$ decreases strictly with $`d(y)`$ by the same sine identity and the strict decrease of $`(\phi^{-1})'`$ with that distance.

The supremum of the lengths of the images of any such arc is therefore $`\pi`$, for otherwise a limiting arc of maximal length in the orbit closure could still be lengthened. Taking complements shows every compact arc of length less than $`\pi`$ can be made arbitrarily short. The statement passes to the original circle since all maps commute with a half turn; the two lifts of the short image have the same length. A subsequence of shrinking arcs tends to a point, which can be moved into $`U`$ by minimality. Thus one word of the group takes the original arc strictly into $`U`$.

Given $`I,f`$ in Theorem A, apply this fact independently to $`I`$ and $`f(I)`$ by elements $`a,b_0`$. Apply the local lemma to $`b_0 f a^{-1}`$ on $`a(I)`$ and undo both changes. Each inverse generator can be replaced to arbitrary global smooth precision by a positive power, by (2) and either periodicity or recurrence of a rotation. This proves part 1 with positive words.

For part 2 fix a lift of $`F`$ satisfying $`F(x+\pi)=F(x)+\pi`$. Apply part 1 on $`[0,\pi-\epsilon]`$ to $`C^1`$ accuracy $`\epsilon`$ with corresponding lifts of the approximants. Over the missing interval both lifts are increasing, with total increments $`O(\epsilon)`$ by the half turn and endpoint control. This supplies uniform and $`W^{1,1}`$ convergence globally. Uniform convergence of inverses follows at once, and the derivative assertion by the change of variables
```math
   \int |(W^{-1})'-(F^{-1})'|
      =\int \left|1-\frac{W'(x)}{F'(F^{-1}(W(x)))}\right|\,dx
          \longrightarrow 0 ,
```
for the approximating words $`W`$, integrating over one period. This proves part 2.

### 7. An irrational step gives global smooth approximation

Relabel the two steps temporarily so the first is irrational. Work in its phase $`x`$, writing $`\phi`$ for the transition to the other phase, and $`S=\phi^{-1}R_\delta\phi`$ with $`\delta`$ the other rotation angle in $`(0,\pi)`$. The global smooth closure contains every rotation, as well as $`S`$ and $`S^{-1}`$. Thus it contains the flows of $`\partial_x`$ and of
```math
              S_*\partial_x=v(x)\partial_x,\qquad
              v(x)=S'(S^{-1}x)>0 .
```
Here $`v`$ has least period $`\pi`$. Indeed $`\phi'`$ now strictly increases or strictly decreases with $`d(x)`$, depending on the order of the marks. The equation $`S'(z)=1`$ says $`d(z)=d(Sz)`$, equivalently $`2\phi(z)\equiv-\delta\bmod\pi`$, since $`\delta\not\equiv0\bmod\pi`$. This gives exactly two solutions modulo $`\pi`$, also for $`v=1`$. A nonconstant continuous function with period $`\pi`$ has least period $`\pi/k`$ for an integer $`k\ge1`$. If $`k>1`$, there must still be at least two such solutions in each least period, because $`S'`$ averages to one over a period of length $`\pi`$ and so $`v`$ takes values on both sides of one. This proves the assertion.

The positive Fourier frequencies of $`v`$ in units of two have gcd one. They cannot be confined to the single index one. Otherwise
```math
         v(x)=a+b_0\cos 2x+c_0\sin 2x
              =u(x)^{\mathsf T}M u(x),\qquad
         u(x)=(\cos x,\sin x)^{\mathsf T},\quad M>0 .
```
Since $`(S^{-1})'=1/v`$ has mean one, $`\det M=1`$ (diagonalize and integrate with the tangent substitution). The angle of $`M^{1/2}u(x)`$ then has derivative $`1/v`$, so $`S^{-1}`$ is its lift up to rotation. Thus $`S`$ preserves the projective structure of the angle coordinate $`\tan x`$, as do all rotations. This contradicts Theorem B.

Fields with flows in the global smooth closure are closed under linear combinations, brackets and smooth limits by the same product and jet argument as in §5. Rotation conjugacy and taking Riemann sums against sines and cosines give both real modes for each nonzero Fourier coefficient. Complexifying, write $`e_j=e^{2ijx}\partial_x`$. The formula
```math
                       [e_j,e_k]=2i(k-j)e_{j+k}
```
gives all differences of distinct positive indices by using the negative modes, hence index one by the Euclidean algorithm. There is another positive index, so successive differences give two, and then sums with one give every higher index. The real fields therefore include every smooth $`\pi`$-periodic field by Fourier convergence.

Finally, interpolate a lift of any target in $`\mathcal D`$ with the identity as in §5. Its smooth time-dependent velocity is $`\pi`$-periodic. Time freezing gives global $`C^\infty`$ approximation, proving part 3. $`\square`$

The short-arc assertion does not extend without qualification to arcs containing an antipodal pair: all words preserve that pair relation. The argument for part 3 needs no local discreteness input once Theorem B is known.
