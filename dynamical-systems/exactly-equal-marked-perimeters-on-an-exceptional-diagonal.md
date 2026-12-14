# Exactly equal marked perimeters on an exceptional diagonal
## Rational interpolation, frozen polygons and an arbitrary finite number of samples per exponential window

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　一个外层下标只读一条最大周长时，足够密的下标可恢复局部动力学；这里让下标真的很稀。两张解析严格凸桌的最大周长可以在同一条无穷对角线上**逐项恰好相等**，而双曲周期轨的正规形已经不同。每个内层深度都在外层下标的 $`\sqrt2`$ 倍加常数附近。
>
> 稀到什么程度？窗的右端是左端的指数函数。可以预先指定任意一个正整数，让它成为这种窗中反复达到的样本数上限。因而一般的“每窗无界”条件不能代之以任意统一的有限配额。构造的要点是让周长之差给出一个可调的有理插值问题。很早的多边形连顶点都不再移动，最近的几个则同时重新求解。只让周长差偶尔小到不可见，不能推出这里的精确相等。

### 1. The counterexample

For a positively parametrized planar billiard write $`L_{P,Q}`$ for the maximum perimeter of Q steps with winding P, using a period-one lift with increments in $`[0,1]`$. Work at $`p/q=1/2`$. Write

```math
\begin{split}
 U&=n+1,\qquad V=2n+1,\\
 (\mathcal P,\mathcal Q)&=m(2U+1,2V+2)+(U,V),\\
 \mathcal L(n,m)&=L_{\mathcal P,\mathcal Q}.
 \end{split}                                                       \tag{1}
```

Thus $`(2V+2)U-(2U+1)V=1`$, and (1) is primitive. We use a unique maximizing diameter up to cycling, with hyperbolic two-step return, and a unique increasing minimizing connection, up to lift and shift, transverse at the connection. More precisely, index the lifted diameter sites by $`a_j`$ in increasing order with $`a_{j+2}=a_j+1`$. The connection minimizes excess negative chord length between phases $`a_j`$ and $`a_{1+j}`$: subtract twice $`\beta(1/2)`$ per two steps, where $`\beta(P/Q)=-L_{P,Q}/Q`$ with its convex continuous extension. Use the lifts of [D, §1] below.

**Theorem.** For every positive integer s there are two such strictly convex regular real analytic tables of positive curvature, with common stable multiplier $`e^{-\ell}`$, such that:

* Both return exponents in hyperbolic symplectic normal form have nonzero first derivative. Their normal forms are **different**, even allowing overall reversal.
* There are strictly increasing sequences of positive integers $`n_j,m_j`$ with

```math
\mathcal L(n_j,m_j)=\widetilde{\mathcal L}(n_j,m_j),\qquad
      m_j=\lfloor\sqrt2\,n_j\rfloor                           \tag{2}
```

with $`m_j=\sqrt2\,n_j+\beta_*+O(n_j^{-1})`$ for a real constant $`-1<\beta_*<0`$. The equalities are exact.
* There is a real rational function R such that

```math
0<|m_j-R(n_j)|=\exp(-\ell n_j+O(\log n_j)) .                \tag{3}
```

Consequently no convergent real Puiseux germ at infinity gives the exact depths infinitely often.
* The samples can be taken with

```math
\frac{n_{j+1}}{n_j}\longrightarrow\infty,\qquad
      \log n_{j+s}=\ell n_j+n_j^{2/3}+O(1).                       \tag{4}
```

In particular for **each** fixed $`0<c\le\ell`$, the limsup, as $`X\to\infty`$, of the number of sampled indices in $`[X,\exp(cX)]`$ is s. For $`c>\ell`$ it is $`s+1`$.

This concerns a selected infinite list, not the number of all possible agreements. In fact the same $`\ell`$ can be used for every s. Arbitrarily close tables suffice, and for any prescribed finite order one may require agreement of the periodic normal forms through that order.

**Inputs and scope.** We use the following companion results, with their indicated inputs.

* [D, *A diagonal in the double Farey spectrum of a convex billiard*](a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md), §§1–2, for localization and the cyclic cost.
* [M, *One mark per scale at a nonlinear billiard saddle*](one-mark-per-scale-at-a-nonlinear-billiard-saddle.md), §§2–3, for the center and the seam. We use only the transverse case. Theorem 1 there shows why the finite quota in (4) matters: for nonlinearity on at least one side, unbounded counts in those windows for every $`c>0`$ suffice for recovery, even with superexponentially small errors in n.
* [J, *Almost invisible perturbations of an analytic billiard*](almost-invisible-perturbations-of-an-analytic-billiard.md), Theorem 2 and (10)–(12), for the geometric starting point and the local variation formula specified in §2. The exponentially close sampling construction there motivates our use of a pole at infinity. We do not need its sampling assertion.

We will prescribe jets in progressively higher but always finite degrees to vary the **number** s, not take an infinite formal jet limit. The infinite limit for fixed s is in a fixed strip of analytic boundaries. The issue is simultaneous exact interpolation of an increasing number of rational polygons. We make no priority assertion.

### 2. Coordinates and geometry

Fix a transverse table as in [J] with nonzero first Birkhoff coefficient. Such initial tables are supplied in [*Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), §9, also used in [J]. Use a small neighborhood of the starting table of real analytic parametrizations on a fixed closed complex strip (holomorphic inside, real on the real line), with the supremum norm. Shrink it, and the strip if necessary, in the constructions below. Keep the two diameter sites and their first boundary jets fixed. Write the normal form of the two-step return as

```math
(X_0,Y_0)\mapsto(X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\qquad
       I=X_0Y_0,\quad \Phi(0)=\ell,\quad\Phi'(0)=g\ne0.
```

We will keep the linear return fixed. In particular $`\mu=e^{-\ell}\in(0,1)`$ is fixed. Put $`\Omega(I)=\int_0^I(\Phi(v)-\ell)\,dv`$.

In [D, §2] cut the excursion between times $`-2R_0,2R_0+1`$, with a sufficiently large fixed $`R_0`$. Use the graph taking
$`(I e^{-r'},e^{r'})`$ to $`(-e^{s'},-J e^{-s'})`$. In these variables $`dS=r'\,dI+s'\,dJ`$, $`S(0,0)=0`$. The graph is analytic by transversality. A constant shear normalizes $`r'=s'=r_*`$ at zero actions. Use

```math
a=-e^{2r_*},\qquad \widehat S=S-r_*(I+J),\qquad
       k=n-2R_0,\qquad t=e^{-\ell k},\qquad \theta=kt .              \tag{5}
```

We keep both unnormalized linear coefficients fixed after choosing the starting table. Thus subsequent differences are unchanged by this normalization.

Here is the local input from [J] in the form we use.

1. One may vary independently the finite coefficients of $`\Phi`$ above its constant, the excursion excess $`\beta'_+(1/2)/2`$, and the ordinary Taylor coefficients through any fixed degree J of the graph primitive before normalization, excluding its constant. The diameter data through second boundary jets can be fixed. The functionals are analytic locally in a fixed strip norm; only bounded first and second derivatives for fixed lists are needed.
2. On variations of the boundary in the radial direction of the current parametrization, flat to a sufficiently high **finite** order at the periodic sites, the last two groups (excess and primitive) are read to first order by the collision formula of [J]. At any chosen interior cut sites, with position functions $`z_i(I,J')`$ in the boundary parameter, the contribution is the J-jet of

```math
\sum_i w_i(I,J') h(z_i(I,J')),             \tag{6}
```

up to a fixed invertible sign convention on the excess and nonconstant terms. Here $`h`$ is the radial variation, $`w_i(0,0)\ne0`$. The remainder for disjoint small arcs containing just those individual connecting sites, away from the diameter, is bounded by a fixed $`C^K`$ norm of h on the complement. All constants are local and uniform for nearby tables, using their own connecting sites. The order of flatness can also ensure zero variation of every periodic coefficient being used. We use the same order of vanishing on the *actual* perturbations to fix these periodic coefficients exactly: the finite normal form uses finite jets at the diameter.

We choose enough interior sites for (6) before fixing the cut. By [J, §4] their gradients $`d z_i(0,0)`$ have distinct projective directions and can all be required nonzero on

```math
(1,1),\ (1,\mu),\ (\mu,1).            \tag{7}
```

Indeed any two such gradients are independent by the pinned Jacobi argument there, and extending the cut through ordinary returns does not change the two action variables. We discard at most three directions and use $`J+1`$ of the others. The sites are isolated from the rest of the connector in the boundary parameter, by order and the limiting diameter. The choices persist locally. Powers of the gradients through order J span in each homogeneous degree by the binary Vandermonde determinant. Thus prescribed scalar jets of h at these sites in (6) give full rank, by triangularity. Here and below $`J'`$ in (6) denotes the second graph variable, not the jet order J.

For later use we can suppose the skew part of the cubic graph jet is

```math
Q(X,Y)=\sigma(X^2Y-XY^2)+\sigma_0(X^3-Y^3),\qquad
                              \sigma\ne0 .                          \tag{8}
```

Indeed it is freely variable by the same input. We may take one base with (8), the given uniqueness, transverse connection and $`g\ne0`$, independently of s. Further extension of a cut through ordinary returns adds pure terms only, and hence does not destroy (8). The quadratic skew part is always a pure difference and can be discarded in every cyclic cost.

### 3. Two responses of an alternating word

Put $`x_*=a,\ y_*=\mu a`$. Use a cyclic word of $`m+1`$ letters X of wait k and m letters Y of wait $`k+1`$, alternating except for one edge XX. Call this edge the seam. By [D, §2], [J, (14)], the maximum satisfies

```math
\begin{split}
 \mathcal V_m
 &=\frac{-\mathcal L(n,m)-\mathcal Q\beta(1/2)-(2m+1)\beta'_+(1/2)/2}{t}\\
 &=\operatorname{stat}\left\{\sum_i f_i(B_i)
                -\sum_i S_t(B_i,B_{i+1})\right\},\\
 f_i(B)&= B\{\log(B/b_i)-1\}
                  +(\theta/t+e_i)\Omega(tB)/t,\\
 S_t(B,B')&=\widehat S(tB,tB')/t,\qquad
        (b_i,e_i)=(x_*,0)\ \text{or}\ (y_*,1).
 \end{split}                                                       \tag{9}
```

The physical values are in (5); $`t,\theta`$ may also be taken independently near zero. Use the small solution near the limiting letters $`x=x(\theta),y=y(\theta)`$ determined by

```math
\log(x/x_*)+g\theta x=0,\qquad
           \log(y/y_*)+g\theta y=0.
```

Here $`\rho=y/x`$ satisfies $`\rho(0)=\mu,\ \rho'(0)=g\mu(x_*-y_*)\ne0`$. In particular the two letters do not have a constant ratio.

We recall the elementary local details used from [M, §3]. At each site invert $`f_i'`$ against the sum of the two incident graph derivatives. At $`t=0`$ the inverse pivots are given by the nonzero derivatives $`D_X=1/x+g\theta,\ D_Y=1/y+g\theta`$. The derivatives of $`S_t`$ are $`O(t)`$ on fixed smaller boxes, hence this is a contraction of size $`O(t)`$ in the maximum norm. The measured maximizer, which is in these boxes by localization, is unique up to cycling and locally isolated as a stationary polygon. Indeed the stationary equations in these regular coordinates reconstruct the trajectory by the excursion and the waits. This applies uniformly for all large k, $`k\le m\le2k`$, in a small strip ball. For localization in such a ball, pass if necessary to a subsequence converging on a narrower strip by compactness; take the original radius small enough for the same open hypotheses and local charts there. The order and compactness proof of [D, §2], as in [J, §5], then has the same limiting diameter and uniquely normalized connection of that limiting table. Use only the original strip norm in taking perturbations.

On the small branch $`\mathcal V_m`$ is analytic in $`t,\theta`$, bounded by $`O(m+1)`$. For each fixed t degree its coefficient for m large is that of

```math
mD+G,                                \tag{10}
```

where D is the cost per cell of the alternating solution (ordinary period two), and G the seam correction. In fact after j resets from the limiting letters all values are accurate through t degree j, and each uses a neighborhood of radius at most j. Outside a fixed number of sites about the seam this sees exactly the alternating solution. Thus one can simply define the coefficients of G by (10); convergence of any infinite series for G is unnecessary here. This argument includes all $`\theta`$-derivatives of each t coefficient, and works also with small analytic interpolations of the graph functions. Taylor remainders after any fixed total degree N in $`t,\theta`$ are $`O((m+1)(|t|+|\theta|)^{N+1})`$ by uniform analyticity.

**Symmetric response.** Add the homogeneous polynomial $`P`$ of degree d to the unscaled graph primitive, with a scalar parameter, and differentiate in that parameter at stationarity. For symmetric P the coefficients of $`t^{d-1}`$ in the derivatives of D and G are

```math
-2P(x,y),\qquad -P(x,x).              \tag{11}
```

There are no lower terms. This follows by explicit differentiation of the edge costs. In particular we can use symmetric polynomials zero on the diagonal.

**Skew response.** For skew P of degree $`d>3`$ the center does not change at all. Indeed every alternating pair sees the sum of the two orders, also in its stationary equations. In the seam derivative there are no t powers below $`d+1`$, and

```math
[t^{d+1}]\partial_P G
    =-2\,B_Q(x,y) B_P(x,y)/D_X,\qquad
        B_P(x,y)=P_X(x,y)-P_X(x,x).                                \tag{12}
```

The subscript X is a partial derivative in the first variable. Notice that $`B_Q=-\sigma(x-y)^2\ne0`$.

To verify (12), compare the stationary word with the word for the symmetrized primitive. For the latter, reflection about the seam preserves the solution, so the sum of P over all directed edges is zero. The removed quadratic skew telescopes. The cubic skew first moves the letters at order $`t^2`$. Its forces there at sites with equal neighboring letters vanish. At the left X of the seam, with neighbors Y then X, the force is $`Q_Y(y,x)+Q_X(x,x)=-B_Q`$; at the right X it is $`B_Q`$. Thus the displacements to that order are respectively $`-B_Q/D_X,\ B_Q/D_X`$. Terms transmitted by graph derivatives from another moved letter cost at least one more t power. The gradient of the sum of P has the two corresponding entries $`-B_P,B_P`$. Multiplication by the explicit factor $`-t^{d-1}`$ gives (12). All statements about coefficients here can first be made on a fixed sufficiently long word by (10), without summing remainders over a varying number of sites. The leading responses (11)–(12) are unchanged throughout a finite interpolation which keeps the displayed lower jets.

### 4. A prescribed rational function at the leading scale

Given s put

```math
r=\left\lceil (s+1)/2\right\rceil,\qquad
 \eta=2r-1-s\in\{0,1\},\qquad \gamma=\sqrt2 .
```

Take coprime real polynomials $`A,B`$ of degrees $`r,r-1`$, respectively, with leading coefficients $`\gamma,1`$. If $`\eta=1`$ impose $`A(0)=0`$, always taking $`B(0)\ne0`$. Work in a small compact box of the s free coefficients, denoted collectively by u. We require

```math
A(k)/B(k)=\gamma(k+2R_0)+\beta(u)+O(1/k),\qquad
                        -3/4<\beta(u)<-1/4.                        \tag{13}
```

For $`r=1`$ use $`B=1,\ A=\gamma k+2R_0\gamma-1/2`$ at the center. For $`r\ge2`$ use $`B=k^{r-1}+1`$,
$`A=\gamma k^r+(2R_0\gamma-1/2+\gamma\mathbf1_{r=2})k^{r-1}`$.
These are coprime for large $`R_0`$. All coefficient norms below can be maximum norms, since the dimensions are fixed.

**Jet prescription.** We can specify a finite list of jets of a second table, depending analytically on u and one further parameter E, with $`\Delta`$ denoting second minus first, so that

```math
\begin{split}
 F(k,m)&:=\frac{-\Delta\mathcal L(k+2R_0,m)}{\epsilon t^{H+1}}\\
      &=m B(k)-A(k)
           +t\{m(E+C(k;u))+D_1(k;u)\}
           +O(t^2 k^L),\qquad k\le m\le2k .                        \tag{14}
 \end{split}
```

Here $`\epsilon>0`$ is small and fixed, H and L are fixed integers, and $`C,D_1`$ are polynomials in k with analytic coefficients in u, **independent of E**. The remainder bound is uniform over nearby tables with the specified jets. We can ensure that

```math
A(E+C)+B D_1\quad\text{is not identically zero}  \tag{15}
```

throughout a compact box about the chosen $`(u,E)`$. The diameter, $`\beta,\beta'_+`$, both linear graph coefficients and the periodic exponent through order $`H+2`$ are common. We prescribe a fixed nonzero change at order $`H+3`$ of the periodic exponent, small enough for realization. All changes as functions of $`(u,E)`$ are to be made **only in the excursion jets** once the initial second table has been chosen.

Here are the details. Take an integer $`h\ge2r+5`$ as large as desired and put $`H=h+1+r`$. For total degrees through $`H+1`$ in $`t,\theta`$ the prescribed high periodic change is invisible, by (9). We target the total-degree H differences

```math
\Delta D=\epsilon t^H B(\theta/t),\qquad
           \Delta G=-\epsilon t^H A(\theta/t)                     \tag{16}
```

at that degree, and zero for all lower degrees. Use only the following graph changes:

```math
\begin{array}{ll}
 \text{symmetric, zero on the diagonal:}& h+2+i,\quad 0\le i\le r,\\
 \text{skew:}& h+i,\quad 0\le i\le r .
 \end{array}
```

First set the center differences by symmetric changes. At stage i set the coefficients of $`t^{h+1+i}\theta^j`$, $`0\le j\le r-i`$, by (11). This is possible because the values $`P(x,y)`$ of the indicated symmetric forms have arbitrary $`\theta`$-jet through degree $`r-i`$. Indeed write $`P(X,Y)=X^d p(Y/X)`$; symmetrize a polynomial that vanishes to order two at 1, vanishes through order r at $`1/\mu`$, and has arbitrary jet through order r at $`\mu`$. These interpolation conditions require degree at most $`2r+3`$. Symmetrization means adding its reciprocal $`z^d p(1/z)`$; it leaves the prescribed jet. The factor $`x^d`$ is a unit and $`\rho'(0)\ne0`$.

Then set the seam differences in the same order of i using (12). Skew forms give arbitrary jets of $`B_P`$ through order r: use the same interpolation through order $`r+1`$ at the two reciprocal nodes and subtract the reciprocal, possible for $`d\ge2r+5`$. With the double zero at 1 the result for $`B_P/x^{d-1}`$ is $`(d-\rho\partial_\rho)p(\rho)`$; its jet through order r is arbitrary since $`\mu\ne0`$. This interpolation does not change the center. Neither response alters earlier t powers. Thus the system is triangular, including when the symmetric and skew changes have overlapping ordinary degrees. In particular there are no earlier terms to cancel before $`t^{h+1}`$. We can use fixed linear right inverses at the successive stages, with zero changes at $`\epsilon=0`$.

Finally use one more symmetric change of ordinary degree $`H+2`$, vanishing on the diagonal. By (11) this adds $`\epsilon E`$ to the coefficient of $`t^{H+1}\theta^0`$ of the center difference, with no effect on the seam through that total degree. This proves (14) by (9)–(10) and the uniform Taylor remainder, taking all unused finite graph changes zero. Since $`A\ne0`$, (15) excludes at most one value of E at the chosen u. Choose E in a bounded interval and shrink both boxes. For sufficiently small $`\epsilon`$ and periodic change, [J, Theorem 2] realizes all specifications near the first table. We take as jet order in §2 any fixed $`J\ge H+4`$ and keep unused jets through that order fixed. The different exponent is an obstruction to symplectic conjugacy; for anti-symplectic conjugacy to the inverse use the interchange of the two axes and uniqueness of the ordered exponent as in [J, §3].

### 5. Moving the jets without moving old polygons

We give the quantitative form of interpolation needed for **exact** data. Work with the second table in a small ball as above. All previously chosen markings satisfy $`k\le m\le2k`$, with k distinct and sufficiently large. Suppose some of their maximizing polygons, with $`k\le N`$, are to remain fixed. The integer N can be zero if there are none.

**Lemma 1.** There is a constant $`C_0`$, independent of the old markings, such that, writing

```math
H_N=C_0(1+N)^6 ,
```

any prescribed change of the jet parameters by norm $`\delta\le e^{-H_N}`$ is possible by a continuous choice of new table through the present one, at strip distance at most $`e^{H_N}\delta`$. The periodic sites and all required periodic jets stay fixed. Every frozen polygon keeps the same vertices and is still maximizing. We use this statement in the interior of a fixed local ball, leaving a fixed margin to the edge of the coordinate neighborhood.

**Proof.** Let $`\zeta_i=z_i(0,0)`$ be the selected positions of §2 for the **current** table. A frozen polygon at k stays a distance at least $`c_0 e^{-\ell k}`$ in the period-one circle from each $`\zeta_i`$, with $`c_0>0`$ uniform. Indeed, in the small arcs of §2 only the corresponding interior position of a crossing can occur. The other interior positions and the wait segments miss smaller closed arcs by their limiting positions and the hyperbolic tails. More explicitly, in a long wait the positions within any fixed number of steps from an end converge to the outer connecting tail at that end; outside both such pieces the states are uniformly close to the periodic orbit by contraction and expansion in the normal chart. All convergences are uniform as in §3. The position within a crossing is

```math
z_i(tB_j,tB_{j+1})
          =\zeta_i+t\,d z_i(0,0)(b_j,b_{j+1})+o(t).
```

All three possible coefficients are separated from zero by (7). This proves the distance assertion. It avoids any assumption about separation between **different** frozen polygons.

Collect the parameters of their vertices in a list Z. There are $`O((1+N)^3)`$ of them even counting repetitions, by (1). Form the trigonometric polynomial

```math
W(v)=\prod_{z\in Z}(1-\cos(2\pi(v-z))) .
```

Its strip norm is at most $`\exp(C(1+N)^3)`$, and at each selected site

```math
W(\zeta_i)\ge\exp(-C(1+N)^4).
```

The first estimate uses the bounded strip. For the second, each factor costs at most $`O(1+N)`$ in the negative logarithm by the distance bound.

We construct radial multiplier directions realizing arbitrary bounded J-jets at the selected sites, through functions with double zeros at Z and prescribed high-order zeros at the periodic sites. For a single selected site multiply W by the following factors:

* high fixed powers of $`1-\cos(2\pi(v-z))`$ at the periodic and the other selected sites;
* $`((1+\cos(2\pi(v-\zeta_i)))/2)^M`$ with $`M=\lceil C_1(1+N)^5\rceil`$;
* a polynomial of degree at most J in $`\sin(2\pi(v-\zeta_i))`$ to give the desired jet here.

The last coefficients are bounded by $`\exp(C(1+N)^4)(1+M)^C`$. This follows by truncated Taylor division, using the lower bound at the site, the fixed order J and the nonzero derivative of sine. The resulting directions have strip norms bounded by $`\exp(C'(1+N)^5)`$. On the complement of the selected arcs the $`C^K`$ norm is at most

```math
\exp(C(1+N)^4)(1+M)^{C} e^{-c_1 M},
```

by differentiating only a fixed number of times; the localization factor there is bounded below one before taking the high power. Choose $`C_1`$ sufficiently large. By (6) and its triangular rank calculation, these finitely many directions, with the corresponding radial vector of the current boundary, give a uniformly bounded right inverse in **coefficient space** for the required nonperiodic jet map. Thus there is a right inverse of strip norm at most $`\exp(C'(1+N)^5)`$, increasing $`C'`$ if necessary.

Use the finite-dimensional affine family in the image of this right inverse. In the coordinates of the target jets the derivative at zero is the identity. In a smaller ball the second derivative has norm at most $`\exp(C''(1+N)^5)`$ by the uniform strip derivative bounds of §2. Contraction of the nonlinear remainder on a ball twice the size of the desired jet change proves the stated bounds and continuous dependence, after increasing $`C_0`$. The prescribed jet changes depend with bounded derivatives on the parameters. The periodic jets stay fixed by the high zeros. A double zero at every old vertex leaves each frozen polygon stationary with exactly the same length.

For clarity, stationarity here suffices along the small line segment to the new parametrization. For fixed old integers, the set of times on that segment at which the frozen polygon is maximizing is closed by compactness and continuity. It is also open: a maximizing configuration converging to a maximizing one at such a time must coincide locally with the frozen one, up to cycling, by uniqueness of the maximum and local uniqueness in the stationary boxes of §3. The crossing and chart choices are regular there and persist for fixed integers. This proves the lemma. $`\square`$

### 6. Arithmetic and initialization

In the rest of the proof all tables are actual tables, and only the second is moved. Use $`u`$ for the s polynomial coordinates in (13) and E for the last coordinate. Denote by $`\delta A,\delta B`$ their linear changes from changing u. At each current u the map

```math
\delta A\,B-A\,\delta B=k^\eta P(k),\qquad
                              \deg P\le s-1                          \tag{17}
```

is a linear isomorphism from the changes to the coefficients of P, uniformly on the chosen small box. Indeed the degree is at most $`2r-2=s-1+\eta`$ before dividing, and the constant vanishes if required. The kernel is zero by coprimality and the fixed leading coefficients. The dimensions agree. Importantly, since $`A,B`$ are affine functions of u, the change in $`mB(k)-A(k)`$ is **exactly**

```math
-\frac{k^\eta}{B(k)}P(k)
                         +(m-A(k)/B(k))\,\delta B(k).               \tag{18}
```

At every large scale Y choose an integer $`z\in[Y,2Y]`$ and an integer m so that

```math
|m-A(z)/B(z)|\le C/Y .                       \tag{19}
```

This is uniform in u. Indeed the denominators $`q_j`$ in
$`p_j+q_j\sqrt2=(1+\sqrt2)^j`$ have successive ratios at most three; $`p_j,q_j`$ are coprime and
$`|\sqrt2-p_j/q_j|\le q_j^{-2}`$. Use $`q_j\asymp Y`$ consecutive integers in the interval. Their irrational rotation, measured from the initial point, approximates a shifted $`1/q_j`$ grid with error at most $`1/q_j`$. Now use (13). In all applications m is automatically $`\lfloor\sqrt2(z+2R_0)\rfloor`$.

**First s samples.** Take $`K_0`$ large. For $`i=1,\dots,s`$, use (19) at scales $`K_0^{D_0^{\,i-1}}`$, with a fixed sufficiently large integer $`D_0>100(s+L+10)`$. We explain how to choose the parameters and these integers together; a simultaneous rounding at all s scales would not suffice.

First impose only $`m_i B(k_i)-A(k_i)=0`$. When the first $`j-1`$ equations hold, choose $`k_j,m_j`$ from (19) at the current parameters. In (17) use

```math
P(k)=w k^{s-j}\prod_{i<j}(k-k_i).
```

This preserves the previous equations exactly by (18). At $`k_j`$ the first term of (18) per unit w has magnitude comparable to $`k_j^{r-1}`$. For $`r\ge2`$ the second term is at most
$`C k_j^{r-3}(1+k_{j-1})^s`$ per unit w by (19), using $`k_0=0`$; for $`r=1`$ that term is absent. The desired residual is $`O(k_j^{r-2})`$. Thus $`w=O(1/k_j)`$ suffices, with coefficient changes $`O((1+k_{j-1})^s/k_j)=o(1)`$. This successive construction stays interior to the box.

Keep E fixed. The s leading equations now have an invertible linear part in u, by (17)–(18) and interpolation at the $`k_i`$. Its inverse is bounded by a power of $`K_0`$, since the nodes are distinct integers and all are bounded by a fixed power of $`K_0`$. By Lemma 1 with $`N=0`$ we have a continuous family realizing nearby parameters. Throughout a sufficiently small neighborhood the difference between these leading equations and the actual equations $`F(k_i,m_i)=0`$ has norm $`O(K_0^{C}e^{-\ell K_0})`$ by (14). Move this difference to the right and apply the inverse linear part. The resulting continuous map takes the closed parameter ball of radius $`e^{-\ell K_0/2}`$ about the leading solution into itself for large $`K_0`$. Brouwer's theorem gives simultaneous **exact** equalities at the first s marks. They have not yet been frozen.

### 7. A sliding interpolation problem

At an inductive stage the last s samples with exact agreement have indices

```math
x_0<x_1<\cdots<x_{s-1}.
```

These denote k indices, not n indices; in this section $`x_i`$ are integers, not the limiting letter of §3. Freeze all **earlier** polygons by Lemma 1 and let N be the largest earlier k, or zero. Write $`x=x_0,\ T_i=e^{-\ell x_i},\ T=T_0`$. At the current parameters choose the next $`z=x_s,m_s`$ by (19) at scale

```math
Y=\exp(\ell x+x^{2/3}).                  \tag{20}
```

Denote the old depths by $`m_i`$, $`0\le i<s`$. In particular $`m_i\asymp x_i`$, and from (14)

```math
|m_i-A(x_i)/B(x_i)|\le C T_i x_i^{C}\quad (i<s).
                                                                    \tag{21}
```

At every stage we can use

```math
(1+N)^6=o(\sqrt x),\qquad \log x_{s-1}=o(\sqrt x),
               \qquad x_{i+1}>x_i^{30}.                            \tag{22}
```

These hold uniformly as $`K_0`$ grows. Indeed the first s nodes have the stipulated power gaps; the first new node dominates every fixed power of the seed nodes. Successive nodes produced by (20) preserve the power gaps by induction, since their logarithms are asymptotic to $`\ell`$ times the nodes s places earlier. For the last old node either it is a seed, or its logarithm is $`O(1+N)`$. This proves (22), also for $`s=1`$.

We claim that all $`s+1`$ equalities, including the new one, can be made exact while changing u and E by at most $`O(e^{-x^{2/3}/3})`$. To see the scales, use coordinates $`P`$ from (17) at the current parameters and $`e=\delta E`$, in the box

```math
\|P\|\le T e^{-x^{2/3}/4},\qquad |e|\le e^{-x^{2/3}/3}.
                                                                    \tag{23}
```

The needed continuous realization by Lemma 1 is available by (22).

Multiply each equation (14) by the **old** $`B(x_i)/x_i^\eta`$. Subtract the old zero at each $`i<s`$. By (18), (21) and smoothness of the finite polynomials in (14), the equations can be written

```math
\begin{aligned}
        P(x_i)-h_i e&=\rho_i(P,e),\qquad
                    h_i=T_i m_i B(x_i)/x_i^\eta,\quad 0\le i\le s,\\
        |\rho_i|&\le C x_i^{C}
                    (T_i\|P\|+T_i^2),\qquad i<s,\\
        |\rho_s|&\le C z^{s-2}.
 \end{aligned}                                                       \tag{24}
```

Here the remainders are continuous. The $`T_i^2`$ term uses only a uniform bound on the two actual remainders, not a derivative estimate for them. No $`T_i|e|`$ term remains at the old sites, because E changes exactly the one stated coefficient. For the last inequality the current leading residual after multiplication is $`O(z^{2r-3-\eta})=O(z^{s-2})`$ by (19). The term containing $`\delta B`$ in (18) is smaller by another power when present. The exponential corrections there are smaller still. This also gives $`O(1/z)`$ when $`s=1`$.

Let $`L_i`$ be the Lagrange polynomial for $`x_i`$ on the **old s nodes**, and put

```math
Z=\sum_{i<s}L_i(z)h_i-h_s.
```

For all large x, $`Z\ne0`$ and

```math
\begin{split}
      |Z|&\ge z^{s-1}T e^{-O(\sqrt x)},\\
      \|L_i\|+|L_i(z)|/z^{s-1}&\le e^{O(\sqrt x)} .
 \end{split}                                                       \tag{25}
```

Indeed each denominator in $`L_i`$ is a product of nonzero integers of magnitudes at most $`x_{s-1}`$, giving the upper bounds by (22). The first term has $`|L_0(z)|\ge(z/(2x_{s-1}))^{s-1}`$ and $`h_0`$ is T times a positive quantity bounded above and below by powers of x. By the gaps in (22) it dominates the other terms. The empty product convention covers $`s=1`$.

For fixed right sides in (24) solve by interpolation:

```math
e_{\rm new}=\frac{\rho_s-\sum_{i<s} L_i(z)\rho_i}{Z},
    \qquad
    P_{\rm new}=\sum_{i<s} L_i(\rho_i+h_i e_{\rm new}).            \tag{26}
```

Equations (22), (24), (25) give uniformly on (23)

```math
\begin{split}
 |e_{\rm new}|&\le e^{O(\sqrt x)}
            \{1/(zT)+\|P\|+T\}\le e^{-x^{2/3}/2},\\
 \|P_{\rm new}\|&\le T e^{O(\sqrt x)}
            \{|e_{\rm new}|+\|P\|+T\}\le T e^{-x^{2/3}/4}.
 \end{split}
```

Here $`1/(zT)\le e^{-x^{2/3}}`$ by (20). The map (26) is a continuous self-map of (23); a fixed point gives all the required exact equations. This proves the claim. At the next stage the oldest of these $`s+1`$ polygons is included in the frozen list. Thus the expense of exact boundary interpolation is charged only up to N, not up to $`x_{s-1}`$.

### 8. Passage to the limit

By (22)–(23), (17) and Lemma 1 the strip changes at the successive stages are bounded by

```math
e^{-x^{2/3}/4}
```

for sufficiently large initial $`K_0`$, with x running through the consecutive first nodes of the sliding lists. The sum can be made arbitrarily small. In particular the parameters remain interior to the fixed box, and all deformations stay in the uniform coordinate and selection neighborhood. The analytic parametrizations converge in the fixed strip and the finite jet conditions pass to the limit. Every earlier exact equality persists: before freezing it is among the equations reimposed at each step, and after freezing the polygon is unchanged. Continuity of each finite maximum proves (2) for the limiting tables. The specified nonzero higher periodic coefficient difference also persists.

Let $`A,B,E,C,D_1`$ now be the final parameters and polynomials. On the exact samples (14) gives first (21), then

```math
m-\frac{A(k)}{B(k)}
        =-t\,\frac{A(k)(E+C(k))+B(k)D_1(k)}{B(k)^2}
                         +O(t^2 k^{C_*})                           \tag{27}
```

with a fixed exponent $`C_*`$. By (15) the rational multiplier is nonzero and has absolute value bounded above and below by powers of k eventually. This proves (3) for $`R(n)=A(n-2R_0)/B(n-2R_0)`$. A nonzero convergent Puiseux germ cannot be exponentially small on an unbounded sequence of positive arguments. Subtracting R proves the assertion about exact Puiseux sampling. The extra constant term statement of (2) follows from (13). In particular the relevant rotation by $`\sqrt2`$ in the choice of the next mark was not replaced by a freely chosen Liouville slope.

Equations (19)–(20) give (4), since the translation $`n=k+2R_0`$ changes the logarithmic formula by $`O(1)`$. For $`0<c\le\ell`$ the node $`n_{j+s}`$ lies beyond $`\exp(c n_j)`$ eventually, while the preceding one, if different from $`n_j`$, has logarithm $`O(n_{j-1})=o(n_j)`$. For $`c>\ell`$ the node $`n_{j+s}`$ is inside but $`n_{j+s+1}`$ is outside. Among intervals with the same first retained node, starting at that node gives the largest possible right endpoint. This proves the claimed limsups and completes the proof. $`\square`$

The ceiling on the number of samples in an exponential window in the necessary exceptional alternative of [M] is therefore inherently nonuniform, even for the **same** floor rule $`m=\lfloor\sqrt2 n\rfloor`$, the same base table, transverse selection and exact noiseless data. This says nothing against recovery from all sufficiently large n, from two different depths at each retained n, or from the distinct sampling rules in [D].