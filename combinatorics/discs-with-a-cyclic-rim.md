# Triangulated discs with a cyclic rim
## Three colours, any number of turns, and the area law at criticality

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**中文导读。** 在圆周上写 $`abcabc\ldots abc`$，把盘剖成三角形。禁止横跨圆周的弦，也不许一个内点同时看到两个同字母的边界点。九边形最少需要五个内点，恰有 54 种最省的画法。对任意圈数，我们给出统一代数式。把每张图按三角形个数加权到临界点，圈数变大时，内点数除以边长的平方有逆伽马分布；若再指定一个三角形，尾部变重，形状参数从 $`3/2`$ 降到 $`1/2`$。结论含逐格误差和总变差。

## 1. Results

Take a simplicial triangulation of a closed disc, with a specified rim in cyclic order of length $`n=3h`$, $`h\ge1`$. The colours of its successive vertices are the residues modulo three, starting at zero. We require

* no chords of the rim;
* no interior vertex adjacent to two rim vertices of the same colour.

Let $`b_{h,k}`$ count isomorphism classes fixing the ordered rim, with $`k`$ interior vertices. There is no symmetry factor: a prescribed rim edge fixes the incident face and hence every face. Put

```math
 \begin{gathered}
 p=n-1,\quad f_{h,k}=2k+n-2,\quad
 H_h(z)=\sum_{k\ge0} b_{h,k} z^k,\quad
 U_h(c)=c^{n-2}H_h(c^2),\quad B_h(c)=\frac{cU_h'(c)}{2n},\\
 \rho=27/256,\qquad c_*=\sqrt\rho,\qquad
 z=\frac{v}{(1+v)^4},\quad v(0)=0,\qquad y=(1-v)(1+v)^2 .
 \end{gathered}                                                       \tag{1}
```

Here $`f_{h,k}`$ is the face count. Thus $`B_h`$ gives the sum with one face marked, divided by $`6h`$, not the unmarked sum. We use no assumptions about what may be glued to this rim.

**Theorem 1.** The series $`\sum_{h\ge1}u^h H_h(z)`$ is algebraic. For each $`h`$, $`H_h`$ is rational in $`v`$, with an effective recursion using just a two-component series. For $`h\ge2`$ the minimum possible $`k`$ is $`\lceil n/2\rceil`$. If $`C_j=\binom{2j}j/(j+1)`$, the number of minimizers is

```math
 \begin{cases}
 2C_{m-2},& n=2m,\\
 n\big(C_{m-1}+\displaystyle\sum_{1\le i<m,\ i\equiv2\bmod 3}
               C_{i-1} C_{m-i-1}\big),& n=2m+1 .
 \end{cases}                                                         \tag{2}
```

The first three functions are

```math
 \begin{split}
 H_1 &=y,\\
 H_2 &=\frac{v^3(1+v)^8}{1-v}
  (2+10v-51v^2+33v^3-4v^4-2v^5),\\
 H_3 &=\frac{v^5(1+v)^{14}}{(1-v)^3}
 (54+321v-984v^2-2736v^3+6489v^4-3287v^5\\
 &\hspace{49mm}{}-426v^6+219v^7+599v^8-342v^9+36v^{10}+9v^{11}).
 \end{split}                                                         \tag{3}
```

In particular

```math
 \begin{gathered}
 H_3(\rho)=10902774480896/847288609443,\qquad
 2\rho H_3'(\rho)=368029305143296/94143178827,\\
 B_3(c_*)=c_*^7\cdot1694291583827968/7625597484987 .
 \end{gathered}                                                       \tag{4}
```

For each fixed $`h`$, there is an effective $`\alpha_h>0`$ with

```math
 b_{h,k}=\alpha_h\,\rho^{-k} k^{-5/2}(1+O_h(k^{-1})).
                                                                         \tag{5}
```

In particular $`B_h(c_*)`$ is finite, while $`B_h'(c)`$ diverges at $`c_*`$.

The asymptotics in the opposite direction use positive algebraic constants $`x_0,D,L,\lambda`$ of §4. Approximately these are $`0.249786,0.455141,0.147938,2.391925`$. Write $`y_*=32/27`$.

**Theorem 2.** As $`h\to\infty`$,

```math
 \begin{split}
 U_h(c_*)&=\frac{3c_*y_* L D^{3/2}}{\Gamma(-3/2)}
        (c_*y_*/x_0)^p\,p^{-5/2}(1+O(p^{-1/2})),\\
 B_h(c_*)/U_h(c_*)&=\tfrac12\lambda^2 p(1+O(p^{-1/2})),\\
 \alpha_h/H_h(\rho)&=\frac{\lambda^3 p^3}{4\sqrt\pi}(1+O(p^{-1/2})).
 \end{split}                                                        \tag{6}
```

Under the critical weights, let $`K`$ be the interior size, so its law is $`b_{h,k}\rho^k/H_h(\rho)`$. Uniformly for integers $`k\ge0`$, writing $`s=k/p^2`$,

```math
 \left|p^2\Pr(K=k)-g(s)\right|\le
 \frac{C p^{-1/2}}{(1+s)^{5/2}},
 \qquad
 g(s)=\frac{\lambda^3}{4\sqrt\pi}\,s^{-5/2}\exp[-\lambda^2/(4s)] .
                                                                         \tag{7}
```

Take $`g(0)=0`$. In particular, up to total variation $`O(p^{-1/2})`$, multiply an inverse gamma variable of shape $`3/2`$ and scale $`\lambda^2/4`$ by $`p^2`$, then round. If a face is marked, use shape $`1/2`$ instead, with the same scale and error order.

## 2. The two series

For clarity we derive the dissection, an unweighted generalization of [The projective triangle polynomial, §§2–4](the-projective-triangle-polynomial.md). Give each face weight $`c`$, $`z=c^2`$. Let $`D_j`$ be the unrestricted series of simplicial discs with ordered rim length $`j`$, with the empty edge $`D_2=1`$. The triangle has series $`cy`$ by [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3) (divide by the interior factorial; use Lagrange inversion in (1)). Peeling one rim edge of a $`j`$-gon, $`j\ge3`$, gives

```math
 D_{j+1}=(c^{-1}+D_3)D_j-\sum_{i=1}^{j-2}D_{i+1}D_{j-i}.
```

The sum accounts for old third corners. A new third corner lengthens the rim; exclude the original edge as a chord, for which the removed contribution is $`D_3D_j`$. Hence

```math
 \begin{gathered}
 F(s)=\sum_{j\ge2} D_j c^{j-2}s^{j-1},\qquad
 zsF(s)^2+(1-(1+zy)s)F(s)=s-s^2,\\
 F(1)=y,\qquad F'(1)=(y-1)/(zy),\qquad
 R(t)=z\big(F(1+t)-y-tF'(1)\big).
 \end{gathered}                                                         \tag{8}
```

These substitutions are formal in $`z`$, since the term indexed by $`j`$ is divisible by $`z^{j-2}`$.

Assume first that some interior vertex is present. Join each interior vertex to its rim neighbours by its actual edges, and keep just the stars with at least two spokes. A retained hub has two or three terminals on the rim, all differently coloured. Draw in a convex $`n`$-gon the side of each pair or all three sides of a triple, dropping multiplicities. Every rim side occurs: its incident face has an interior third corner. The sides do not cross, since alternating endpoints would force two disjoint spoke paths to meet. A triple occupies its triangular cell, uniquely: its star cuts the disc into three sectors, so every other star is supported in one of the three closed rim intervals.

Along each side between $`A,B`$ the paths through common hubs form an ordered stack. Each incident occupied cell supplies one end hub, and all other hubs of the stack see only $`A,B`$. The region between consecutive paths is a quadrilateral without edge $`AB`$ or further interior common neighbour. Its series is $`(y-1)/y`$: the quadrilateral without $`AB`$ has series $`D_4-D_3^2=y-1`$, and decomposes into a nonempty sequence of these pieces. On the rim there is also the outer incident face. Summing the stack, which must have at least one path, gives $`cy`$ on each rim edge, $`y`$ on a diagonal unless both incident cells are occupied, in which case it gives $`y-1`$.

A free cell with $`j\ge3`$ sides now has a multiple hub at each side, distinct within this cell. Remove the terminal fans; in each gap there is an arbitrary run of hubs seeing just that terminal. The resulting ordinary polygon with $`l\ge j`$ vertices has an extra weight $`c^l`$ from the fans. Its total, fixing the first multiple hub, is

```math
 \sum_{l\ge j}\binom{l-1}{j-1}c^l D_l=[t^{j-1}]R(t).
```

All choices are reversible. One may first insert the triple stars, then the intervening paths in each sector, and then fill the quadrilaterals and the free cells. In particular two regions cannot both contain the same two distinct multiple hubs on their boundaries: arcs between them in the two regions would give a closed curve meeting the spoke diagram only there, separating two spokes at the first hub, though both must run to the rim. This prevents duplicated edges between hubs. The remaining new vertices are private to their regions; the only edges between terminals are the original rim edges. The rule thus enforces simplicity as well as the repeated-colour exclusion.

For a diagonal to be permitted, its span in rim edges must not be divisible by three. Root at the final rim edge. A non-root side of a cell is either a single step of weight $`x`$, or leads across a diagonal to a smaller dissection. The span tracks the power of $`x`$. Let $`a,b`$ be the sums of permitted steps of respective residues 1 and 2 when the **parent is occupied**, omitting the global rim factors. For a free parent the step sums instead are $`u=a+b^2,\ w=b+a^2`$: the extra weight of one on the diagonal to an occupied child counts the two steps of that child, which must have the same residue to give nonzero sum. Set $`\omega=e^{2\pi i/3}`$ and

```math
 R_i(u,w)=\frac13\sum_{j=0}^2\omega^{-ij}R(\omega^j u+\omega^{2j}w).
```

These are just filters for nonnegative combinations of runs of steps. With $`d=y-1`$, the answer is

```math
 \begin{split}
 a&=x+yR_1(u,w)+d b^2,\qquad
 b=yR_2(u,w)+d a^2,\qquad u=a+b^2,\quad w=b+a^2,\\
 \Omega(x,z)&=R_2(u,w)+a^2,\qquad
 H_h(z)=\mathbf1_{h=1}+z y^{p+1}[x^p]\Omega(x,z).
 \end{split}                                                        \tag{9}
```

Indeed the root spans $`p\equiv2\bmod3`$, and $`n`$ outer faces give $`(cy)^n`$. The indicator restores the single triangular face. The equations have a unique zero-constant solution, determined by increasing powers of $`x`$. They are algebraic by (8) and the invertible Jacobian at $`x=a=b=0`$ (after adjoining the three values of $`F`$ near 1, working over $`\mathbb C(v)`$). Since $`\Omega`$ has only powers $`2\bmod3`$, simple substitution proves the joint algebraicity in Theorem 1.

## 3. Exact checks and the fixed-rim tail

Compute $`F_i=[t^i]F(1+t)`$ by $`F_0=y`$ and, for $`i\ge1`$,

```math
 zy F_i=(1+zy)F_{i-1}-\mathbf1_{i\le2}
  -z\left(\sum_{j=1}^{i-1}F_jF_{i-j}
             +\sum_{j=0}^{i-1}F_jF_{i-1-j}\right).
```

This and (9) give rational functions with no poles for $`0<|v|<1`$; zero is removable. To make (3) reproducible here are exact finite recurrences, with $`[x^r]`$ understood in polynomials. No root-of-unity arithmetic is necessary.

1. Start $`A=B=0`$. For $`r=1,\ldots,p`$, form $`T_r=[x^r]\sum_{i=2}^{r} z F_i (A+B+A^2+B^2)^i`$.
2. If $`r\equiv1`$ modulo three, add $`x^r(\mathbf1_{r=1}+y T_r+d[x^r]B^2)`$ to $`A`$. If $`r\equiv2`$, add $`x^r(y T_r+d[x^r]A^2)`$ to $`B`$. Otherwise do nothing.
3. Return $`\mathbf1_{h=1}+z y^{p+1}(T_p+[x^p]A^2)`$.

For $`p=2,5,8`$ these simplify to (3). For example the nonic count starts with $`54z^5+2319z^6+56295z^7+1028349z^8+15811356z^9`$. Applying $`2z\partial_z=2v(1+v)(1-3v)^{-1}\partial_v`$ and taking a removable limit gives (4). All derivatives away from the critical point are likewise effective.

For (2), each interior vertex can furnish the third corner of at most two rim faces when $`n\ge6`$; if two, these form an adjacent pair of rim edges and all three spokes are prescribed. For equality in the lower bound with $`n=2m`$, choose either pairing and triangulate the remaining polygon of $`m`$ hubs. For odd $`n=2m+1`$, choose the sole unpaired edge, say $`0,1`$; the rest must be paired in order. If the hub on $`0,1`$ has no extra spoke, there is just the polygon of $`m+1`$ hubs. Otherwise its extra spoke can only go to $`1+2i`$ for $`1\le i<m`$, since it cannot enter a paired ear. The third colour requires $`i\equiv2\bmod3`$, so $`2\le i\le m-2`$ as $`m\equiv1\bmod3`$. We get polygons of $`i+1`$ and $`m-i+1`$ hubs, as claimed. Triangulating these polygons is unrestricted, with the fan edges already prescribed.

Put $`\epsilon=1-3v`$. At criticality

```math
 \epsilon=\sqrt{8/3}\sqrt{1-z/\rho}+O(1-z/\rho),\qquad
 1+v=4/3-\epsilon/3 .
```

Both $`z,y`$ have zero first derivative in $`\epsilon`$ at zero, hence so does any fixed coefficient in (9). The branch $`v`$ has only the one singularity $`\rho`$ on its convergence circle, by (1) and strict coefficient positivity, or direct inversion. Its square-root expansion converges in a slit neighbourhood. Thus (5) follows with

```math
 \alpha_h=[(1-z/\rho)^{3/2}]H_h(z)/\Gamma(-3/2)
```

where the bracket takes the local Puiseux coefficient. For example, subtract the expansion through exponent two; a Cauchy contour on two rays leaving $`\rho`$ into $`|z|>\rho`$ and a circle of radius $`1/k`$ around $`\rho`$ gives $`O_h(\rho^{-k}k^{-7/2})`$ for the residual, and the binomial theorem gives the stated main term. Positivity is strict: for $`h=1`$ use (8) or the exact triangle count. For larger rims use a single free cell, no diagonals, and the term with no extra singleton fans. The factor $`y^n`$ from the rim alone gives a positive coefficient lower bound of the indicated order on multiplying by any fixed positive monomial from the cell.

## 4. Location of the long-rim singularity

In the remaining sections let $`s_*=4/3`$. The exact branch from (8), written at $`s=1+t`$, is

```math
 \begin{split}
 R(t)&=\frac{1+zy-1/s}{2}-zy-z t F'(1)
      +\frac{1+v-s}{2s(1+v)}\sqrt{1-s/s_v},\\
 s_v&=\frac{(1+v)^2}{4v}
        =s_*+\tfrac23\epsilon+O(\epsilon^2).
 \end{split}                                                        \tag{10}
```

The only apparent singularity at $`s=0`$ is removable. Here $`F,R`$ implicitly depend on $`z`$. At $`z=\rho`$ the last term has a $`3/2`$ power rather than a square root. In particular

```math
 R(1/3)=1/96,\qquad R'(1/3)=1/8,
```

where the prime is in the argument $`t`$.

Write $`Y=(a,b)^t`$ as a column, $`\Phi(Y,z)`$ for the two right sides in (9) without the $`x`$ term, $`\Psi(Y,z)=R_2(u,w)+a^2`$, and $`e=(1,0)^t`$. At $`z=\rho`$ increase $`x`$ from zero up to the unique $`x_0>0`$ at which $`Y_0=Y(x_0,\rho)`$ satisfies

```math
 a+b+a^2+b^2=1/3 .
```

Indeed, while this sum is at most $`1/3`$, the nonnegative Jacobian has column sums at most

```math
 y_* (1+2/3)R'(1/3)+(y_*-1)2/3=10/27<1 .
```

Here summing the two coefficient filters only discards terms of the unfiltered derivative. The increasing real solution thus reaches this boundary, as $`a\ge x`$, and is unique there by contraction on the convex region. Iteration from zero shows it is the value of the positive series up to and including the boundary. Both entries at the endpoint are positive.

Use the following derivatives evaluated at $`(Y_0,\rho)`$ and put $`{\bf1}=(1,1)^t`$:

```math
 \begin{split}
 J&=\Phi_Y,\quad M=(I-J)^{-1},\quad
 D=x_0(1+2a,1+2b)Me,\qquad \lambda=\frac{2\sqrt{8/3}}{3D},\\
 L&=\frac{1+y_*\Psi_Y M{\bf1}}{6s_*^{5/2}} .
 \end{split}                                                        \tag{11}
```

They are well defined, with $`D,L,\lambda`$ strictly positive. The equations and branch conditions are algebraic and isolate the point; for example one may solve for $`b`$ from $`b+b^2=1/3-a-a^2`$ and use $`b=\Phi_2`$ to find $`a`$, then $`x_0=a-\Phi_1`$.

Only the three points $`x=\omega^j x_0`$ matter on the $`x`$-circle. In fact $`|a(x)|\le a(x_0)`$, strictly unless $`x^3>0`$ there, because $`a`$ has positive coefficients at 1 and 4. Thus (10) and the Jacobian bound give continuation elsewhere. At $`x=x_0`$ the two rotated arguments in the filters are strictly inside the disc of analyticity by $`u,w>0`$. In addition, for $`|z|=\rho,\ z\ne\rho`$, we have $`|s_v|=1/(4\sqrt{|zv|})>4/3`$, since $`|v|<1/3`$. Positivity majorizes $`Y`$ and its equation's Jacobian throughout both closed discs. Consequently on compact subarcs of this latter $`z`$-circle away from $`\rho`$, the entire closed $`x`$-disc admits joint analytic continuation to a neighbourhood, uniformly. The factor $`|y(z)|/y_*`$ is strictly less than one on those arcs.

## 5. A coefficient estimate uniform through coalescence

Let $`T=1-x/x_0`$ and $`A=2/(3D)`$. Near the positive critical pair the expansion is

```math
 \Omega(x,z)=P_1(T,\epsilon)+LD^{3/2}
 \left((T+A\epsilon)^{3/2}
       -\frac{\epsilon}{D}(T+A\epsilon)^{1/2}\right)
       +O((|T|+|\epsilon|)^2) ,
                                                                    \tag{12}
```

where $`P_1`$ is of total degree at most one. It holds on the continuation with

```math
 |T+A\epsilon|\ge\delta(|T|+|\epsilon|),\qquad
 |\arg(T+A\epsilon)|\le\pi-\delta
```

for any fixed small $`\delta>0`$, locally away from the origin. The square root has its principal sign.

To see this, omit the last term in (10) **just at the unrotated argument** in the filters. This replaces the equations by analytic ones having the same value and $`Y`$-derivatives at the point. Their $`\epsilon`$-derivatives there vanish: for the two rotated arguments this follows from the regular quadratic in (8), and for the remaining regular terms directly. Thus the solution of the regular system satisfies

```math
 Y_{\rm reg}=Y_0-x_0Me\,T+O((|T|+|\epsilon|)^2),\qquad
 s_*-1-u-w=DT+O((|T|+|\epsilon|)^2).
```

For $`r=|T|+|\epsilon|`$, the omitted term at that solution is

```math
 \frac{(DT-\epsilon/3)(DT+2\epsilon/3)^{1/2}}{2s_*^{5/2}}
       +O(r^{5/2}).
```

Its $`Y`$-derivative is $`O(\sqrt r)`$ throughout an $`O(r^{3/2})`$ neighbourhood. Hence there is a unique nearby solution, by applying the inverse regular linearization and contraction in a sufficiently large such ball. It is the desired branch by continuation from $`T>0,\epsilon=0`$. Its first displacement is $`My_*{\bf1}/3`$ times the omitted term, with error $`O(r^2)`$. Adding the direct term divided by three in $`\Psi`$ proves (12).

Here is the resulting coefficient estimate, including the uniformity needed to extract probabilities rather than just transforms. Define

```math
 V_p=\frac{3 L D^{3/2}}{\Gamma(-3/2)} x_0^{-p}p^{-5/2},\qquad
 E_0(u)=(1+u)e^{-u}.
```

For $`p=3h-1`$, small $`|\epsilon|`$ with $`|\arg\epsilon|\le\pi/3`$, and some $`\kappa>0`$,

```math
 [x^p]\Omega(x,z)=V_p\left(E_0(pA\epsilon)
                  +O(p^{-1/2} e^{-\kappa p|\epsilon|})\right).
                                                                    \tag{13}
```

The same assertion holds without the sector restriction for $`|p\epsilon|`$ sufficiently small. In both cases the estimate is of analytic functions on the indicated domains in $`\epsilon`$, extending to zero in the second case.

We include details to distinguish this estimate from transfer at a single fixed singularity. At each of the three rotations subtract the rotated power terms in (12), with the appropriate factor from $`\Omega(\omega x,z)=\omega^2\Omega(x,z)`$. Interpolate away the residual regular values and linear parts in $`x`$ there by a bounded degree polynomial with analytic coefficients in $`\epsilon`$: for each point use the Taylor data of the regular expression, including the power terms subtracted at the other two points. Thus the residual on each sector is $`O(r^2)`$; no polynomial contributes at large $`p`$. Use a contour with local rays

```math
 T=p^{-1}-\eta|\epsilon|+t\exp(\pm i(\pi/2+\eta)),\qquad
 0\le t\le t_0 ,
```

where $`\eta,t_0>0`$ are sufficiently small fixed numbers. These rays lie in the stated sectors: the initial value of $`T+A\epsilon`$ has real part at least $`p^{-1}+(A/2-\eta)|\epsilon|`$ with argument bounded strictly inside a right half-plane. The two ray directions have angular distances from it bounded below $`\pi`$ by a fixed margin (take $`\eta`$ small). For unrestricted arguments with $`|p\epsilon|`$ small simply omit the $`-\eta|\epsilon|`$ term. Complete the contour at the other rotations and outside a fixed enlargement of the circle away from them, using §4. This contour deformation is legitimate even if the first branch point has moved: in the local region between these rays and the inward side the shifted variable stays in the cut plane with the same separation up to reducing $`\delta`$. Indeed any additional inward real displacement increases its real part, preserving the margin with adjusted constants. Away from the three local regions the continuation is uniform for small $`\epsilon`$ by compactness.

On a ray the coefficient integral for the residual is bounded by a constant times

```math
 x_0^{-p}\int_0^{t_0}(p^{-1}+|\epsilon|+t)^2
      e^{-\kappa' p(|\epsilon|+t)}\,dt
       =O(x_0^{-p}p^{-3}e^{-\kappa p|\epsilon|})
```

with possibly smaller $`\kappa`$. For each model power the binomial theorem gives

```math
 [X^p](1-X+A\epsilon)^\beta=
 (1+A\epsilon)^{\beta-p}\frac{p^{-\beta-1}}{\Gamma(-\beta)}
                       (1+O(p^{-1})).
```

Replacing the power of $`1+A\epsilon`$ by $`\exp(-pA\epsilon)`$ costs $`O(p^{-1}e^{-\kappa p|\epsilon|})`$ after extracting the common power of $`p`$, even with a factor $`1+p|\epsilon|`$, by the Taylor remainder for the logarithm. The ratio $`\Gamma(-3/2)/\Gamma(-1/2)=-2/3`$ produces the plus sign in $`E_0`$. The three rotated contributions are equal, proving (13).

Write $`w=p\sqrt{1-z/\rho}`$, with a sign chosen by continuation. Multiplying (13) by the factors in (9), using $`\epsilon=\sqrt{8/3}\,w/p+O(w^2/p^2)`$ and $`y/y_*=1+O(w^2/p^2)`$, gives

```math
 \frac{H_h(\rho(1-w^2/p^2))}{\rho y_*^{p+1} V_p}
      =E_0(\lambda w)+O(p^{-1/2}e^{-\kappa |w|}).
                                                                    \tag{14}
```

This holds in a fixed small disc in $`w`$, and for $`|w|\le c_0p,\ |\arg w|\le 3\pi/10`$, reducing constants if necessary: the factor $`\exp(O(|w|^2/p))`$ is absorbed by the stronger exponential. In a disc about zero the analytic variable is $`w`$, not $`w^2`$; the left side uses the continued rational function of $`v`$. The same estimates hold after dividing the left side by its value at zero. Both sides have zero coefficient at degree one. Since

```math
 E_0(\lambda w)=1-\lambda^2 w^2/2+\lambda^3 w^3/3+O(w^4),
```

Cauchy's estimates at zero give (6), using $`\rho H_h'(\rho)/H_h(\rho)=\mathbb E K`$ and (5).

## 6. The area law

The Laplace transform of $`g`$ is $`E_0(\lambda\sqrt t)`$ for $`\Re t\ge0`$, by differentiating the elementary Gaussian integral for the density $`\lambda s^{-3/2}\exp(-\lambda^2/(4s))/(2\sqrt\pi)`$. Put

```math
 \phi_p(t)=H_h(\rho e^{it/p^2})/H_h(\rho),\qquad
 \phi(t)=E_0(\lambda\sqrt{-it}) .
```

In a fixed small neighbourhood of zero the difference is analytic in $`\sqrt{-it}`$, with norm $`O(p^{-1/2})`$ and zero constant and linear terms in that variable. This follows from (14) with $`w=p\sqrt{1-e^{it/p^2}}=\sqrt{-it}(1+O(|t|/p^2))`$. For $`1\le |t|\le c_1p^2`$ it and its first three derivatives in $`t`$ are

```math
 O\big(p^{-1/2} e^{-\kappa_1\sqrt{|t|}}\big).
```

Indeed (14) applies in discs of radius a small fixed fraction of $`|t|`$, and the change of argument in the leading term costs at most a polynomial in $`\sqrt{|t|}`$ times $`p^{-2}`$ and the same exponential before reducing $`\kappa_1`$. Use the same argument on any compact gap between these ranges. On $`c_1p^2\le |t|\le\pi p^2`$ exponential bounds in $`p`$ for both transforms and their first three derivatives follow from the last paragraph of §4 and (6).

For Fourier inversion, periodize $`\phi(t)`$ with period $`2\pi p^2`$; this changes its value and first three derivatives by an exponentially small amount on the principal interval. With $`\chi`$ a smooth cutoff equal to one near zero and supported in the small neighbourhood, remove from the difference its cubic term in $`\sqrt{-it}`$, multiplied by $`\chi`$. Its coefficient is $`O(p^{-1/2})`$. The remainder and its first three weak derivatives have $`L^1`$ norms $`O(p^{-1/2})`$ over the period: after the analytic terms of degrees zero, two and four, the third derivative near zero is $`O(p^{-1/2}|t|^{-1/2})`$. Hence its Fourier integral at $`s=k/p^2`$ is $`O(p^{-1/2}(1+|s|)^{-3})`$, with no endpoint terms. For the removed part the Fourier decay is $`(1+|s|)^{-5/2}`$; for $`|s|\ge1`$ integrate directly on $`|t|\le1/|s|`$ and by parts three times outside, including the boundary terms at the split. Fourier inversion gives (7).

Finally the weight in the marked version is exactly $`(2k+p-1)/(2\mathbb E K+p-1)`$. By (6)–(7) the new density at scale $`p^2`$ is $`2s g(s)/\lambda^2`$ with pointwise error $`O(p^{-1/2}(1+s)^{-3/2})`$, yielding the asserted total variation estimate by summation. In either law replacing point samples by rounded cell probabilities costs $`O(p^{-2})`$ in total variation, since the densities have integrable derivatives.
