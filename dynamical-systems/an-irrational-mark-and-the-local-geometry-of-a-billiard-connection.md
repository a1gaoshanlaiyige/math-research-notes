# An irrational mark and the local geometry of a billiard connection
## Sorting the critical roots and opening an arbitrary finite window

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　取一个双曲有理周期，在它的一侧，沿固定的无理方向反复施加同一个分式线性变换。每次只读平均最优长度，可以只读任意稀的无穷子列。假定周期轨与正向最优接轨分别唯一，并且原回归有非线性。那么这些数确定两条轨附近的解析辛动力学，至多差一次整体反时。结论不是整桌的形状刚性。
>
> 最难处理的是接轨两侧等斜率地相切。一个很长的词中可以同时出现很多待选的临界点，连决定它们分裂的首项也可以为零。这里先用真实极大多边形的排序把选根压到有限个截点，再把相同的字母按邻居逐次分开。无理性使我们能够找到一段任意长、相邻颜色全异的窗口；对窗口中央作变分，窗口外的退化对任意指定的有限阶都没有影响。没有把无理词当作某个固定的周期词。

**Part I of II.** Sections 1–5; [Part II](an-irrational-mark-and-the-local-geometry-of-a-billiard-connection-part-ii.md) contains the proof by splitting the colors.

### 1. Statement

Use a strictly convex planar billiard with regular analytic boundary. In a positive parameter of period one let $`L_{P,Q}`$ be maximum perimeter with Q steps, lifted increments in $`[0,1]`$, and winding P. Write $`\beta(P/Q)=-L_{P,Q}/Q`$, extended by continuity.

Fix a reduced $`v=p/q\in(0,1)`$. Suppose on each of two tables:

* The maximizing orbit of rotation v is unique up to cycling, and the q-return is hyperbolic.
* The increasing minimizing connection is unique up to shift and lift. With lifted periodic sites $`a_i`$ in increasing order, $`a_{i+q}=a_i+1`$, this connection goes from $`a_{jp}`$ to $`a_{jp+1}`$ in phase j, removing lift p and subtracting $`q\beta(v)`$ per q steps.

On at least one table the analytic exponent $`\Phi`$ of this q-return in area normal form must be nonconstant. There is no assumption on contact order, on the slopes of a tangency, or on nondegeneracy of nearby optimizing orbits.

Choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. For any **fixed irrational** $`0<\xi<1`$ put

```math
                    w_n=\frac{p(n+\xi)+h}{q(n+\xi)+b}.
```

**Theorem 1.** If on any unbounded set of positive integers n

```math
                 \beta(w_n)-\widetilde\beta(w_n)
                            =O_C(e^{-Cn})\quad\text{for every } C>0,       \tag{1}
```

then the collision maps agree as marked analytic symplectic germs on neighborhoods of the compact periodic and connecting sets, up to overall reversal. The alternative means an analytic anti-symplectic conjugacy to the inverse.

In particular one can use exact data, with no Diophantine assumption on the fractional part. In view of [B] below, the same assertion for **fixed rational** fractional parts other than $`0,1/2`$ follows by taking their reduced denominator for the excursion count. This comparison does not assert identification from one excursion or two.

We use the following inputs.

* [A, *Moving the rotation number in a sparse marked length test*](moving-the-rotation-number-in-a-sparse-marked-length-test.md), §§1–5, for localization, the two letters, and regular comparisons, including its inputs.
* [B, *Splitting a wait in the marked length spectrum of a convex billiard*](splitting-a-wait-in-the-marked-length-spectrum-of-a-convex-billiard.md), §§4–7, for the fold and the mixed derivative test. We need to repeat the fold and control its effect on adjacent roots; the finite polynomial in that proof cannot simply be used on an infinite word.
* [C, *An odd number of excursions at a nonlinear billiard saddle*](an-odd-number-of-excursions-at-a-nonlinear-billiard-saddle.md), §§2,6, for the symmetric graph and constrained differentiation. We give details of the additional scaling when the linear term of its central equation vanishes.
* [D, *A diagonal in the double Farey spectrum of a convex billiard*](a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md), §2, for translate ordering at the cuts and the converse gluing of real solutions.

### 2. The two letters

Set $`e=\lfloor2\xi\rfloor,\ \rho=\min(\xi,1-\xi)`$, so $`\xi=e+(1-2e)\rho`$. First use rational proportions close to $`\rho`$. By [A, §2], taking a common large cut R, the letters have waits $`k+e_i`$ with

```math
 \begin{gathered}
       k=n-2R,\quad e_X=e,\quad e_Y=1-e,\\
       \mathbf1_{\{Y\}}(i)=\lfloor u+(i+1)\rho\rfloor-
                     \lfloor u+i\rho\rfloor,\qquad u\in[0,1).
 \end{gathered}                                                        \tag{2}
```

Here and below (2) also denotes the word with $`\rho`$ replaced by the rational approximation when a finite cycle is under discussion. At a reduced $`j/d`$ average over u is average over the cyclic shifts. At the irrational proportion we use uniform u. The X runs between Y's have the two consecutive lengths $`\lfloor1/\rho\rfloor-1,\lfloor1/\rho\rfloor`$, unchanged nearby. In particular their lengths are bounded and only one of these lengths is even.

Write

```math
 \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\quad t=\mu^k,\qquad
 \Omega(I)=\int_0^I(\Phi(z)-\ell)\,dz .
```

The return is $`(X_0,Y_0)\mapsto(X_0 e^{-\Phi(I)},Y_0e^{\Phi(I)})`$, $`I=X_0Y_0`$. The finite excursion from $`-Rq`$ to $`Rq+b`$ takes $`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$; its primitive satisfies $`dS=r\,dI+s\,dJ`$. Normalize $`I=J=S=0,\ r=s=r_*`$ at the connecting point, and put $`a=-e^{2r_*}`$, $`a_i'=a\mu^{e_i}`$. At transversality S is analytic in I,J; use $`\nu=1`$. At tangency

```math
 J=MI+c^{-\nu}(s-r_*)^\nu+O(I^2,I(s-r_*),(s-r_*)^{\nu+1}),
 \quad r-r_*=-M(s-r_*)+O(I,(s-r_*)^2),                               \tag{3}
```

where $`c>0`$, $`\nu\ge3`$ is odd, $`0<M\le1`$ by reversal.

Use $`\tau=t^{1/\nu},\ s_\tau(X,Y)=[S(tX,tY)-r_*t(X+Y)]/t`$ with auxiliaries at a singular projection. Let l be the least positive order of a nonconstant term on either table, $`\Phi(I)=\ell+g I^l+\cdots`$, allowing g initially zero. Define the following letters, waits and stationary cost:

```math
 \begin{split}
   f_i(X)&=X(\log(X/a_i')-1)+(T+e_i)\Omega(tX)/t,\qquad \theta=Tt^l,\\
   \log(x_i/a_i')+g\theta x_i^l&=0,\qquad
   D_i=(1+lg\theta x_i^l)/x_i,\qquad x_i=x,y\text{ at X,Y},\\
   \mathcal V&=\operatorname{av}\{ f_i(B_i)-s_\tau(B_i,B_{i+1})\}.
 \end{split}                                                          \tag{4}
```

The $`B_i`$ are stationary action variables. On a rational cycle, physically $`T=k`$, the least value among nearby real stationary solutions gives

```math
      (q(n+\xi)+b)\{\beta(w_n)-\beta(v)\}-\beta'_+(v)/q
                           =t\mathcal V .                            \tag{5}
```

Indeed localization and the cut formula are [A, (8)–(10)], which through that point use no strict inequality on M. Every maximum has $`B_i\to a_i'`$ uniformly; every real solution in the shrinking charts that follow gives an admissible polygon by [D, §2]. When $`M<1`$ or at transversality use the convergent solutions of [A, §2]. If both tables fall there the theorem is already [A, Theorem 1]. Thus we need to handle a table with $`M=1`$, and first to recognize that the other has the same contact.

Hereafter, on such a table use [C, (5)]:

```math
 \begin{split}
 s_\tau(X,Y)&=c\tau\operatorname{stat}_w
       \{D_\tau(X+Y,w)+w(Y-X)\},\qquad c\tau w=(s-r)/2,\\
 D_\tau(\Gamma,w)&=-w^{\nu+1}/(\nu+1)
                 +\tau(A_1\Gamma w^2+A_2w^{\nu+2})+O(\tau^2),\\
 f'_i(B_i)&=m_i=c\tau\{w_{i-1}-w_i+D_{\tau,\Gamma,i-1}
                                           +D_{\tau,\Gamma,i}\},\\
 w_i^\nu&= B_{i+1}-B_i+E_\tau(B_i+B_{i+1},w_i),\qquad
 E_\tau=D_{\tau,w}+w^\nu .
 \end{split}                                                          \tag{6}
```

Each coefficient at order j of $`D_\tau`$ is a polynomial of weight $`\nu+1+j`$, weights $`\nu,1`$ on $`\Gamma,w`$. Thus $`E_\tau=O(\tau w,\tau^\nu)`$, where a list in O means a bound by the sum of the magnitudes. Derivatives in (6) use the unprojected graph. The Y edges have opposite, nonzero leading roots $`\pm(y-x)^{1/\nu}`$, real odd powers on the physical charts.

We clarify two uniform analytic conventions. Equations on a line or cycle are solved in sup norm. An analytic implicit system with finitely many local rules, bounded variables in fixed complex neighborhoods and a limiting triangular derivative with uniformly invertible diagonal blocks and bounded triangular depth has a common local implicit chart. Indeed the inverse at zero is a finite sum of products of bounded local operators. Subtract the residual times this inverse to obtain a contraction on a fixed small ball. This works also for neighborhoods of compact parameter paths by finitely many patches. With local data the Taylor coefficients depend on finite windows, by the recursion with the same inverse. Derivatives on smaller neighborhoods satisfy the uniform estimates by Cauchy's formula. Analyticity in fractional powers below always uses a common finite cover at each fixed step.

Sometimes we first eliminate variables and then divide a residual by a power of scale. Such divisions when justified by local coefficient vanishing preserve the finite-window property for each Taylor coefficient (one may have to use a larger window). We also use continuity of fixed-scale local solutions as functions of a decorated word, where continuity means uniform approximation at a given site by functions of finite windows. Indeed the successive approximations just described have this property, preserved under uniform limits. For division at a fixed nonzero scale there is no issue. These observations permit averaging throughout. For stationarity differentiation under a shift-invariant average, the two neighbor terms cancel after a shift, just as in a cycle.

### 3. Roots in the middle of a run

Give the two exterior edges of each run level zero. On the internal edges of an odd run of length $`2h+1`$ the levels read $`1,\ldots,h,h,\ldots,1`$. In a run of length $`2m+2`$ they read

```math
                  1,\ldots,m,\star,m,\ldots,1.
```

The star is a single edge (the only internal edge if $`m=0`$); m is the same at all stars. Put

```math
  \zeta_j=(1-\nu^{-j})/(\nu-1),\qquad b_j=\tau^{\zeta_j},
            \qquad b_j^\nu=\tau b_{j-1}\quad(j\ge1).
```

For now keep the star variables $`v_i=w_i`$ free with $`v_i/b_m`$ small. All nonstar equations and the letter equations can be solved as in [C, §2]. Indeed write $`w_i=b_j W_i`$ on level j and $`B_i=x_i+\tau n_i U_i`$, with $`n_i`$ the largest incident nonstar scale. Divide the letter equations by $`\tau n_i`$, the level-j equations by $`b_j^\nu`$. These are analytic in fractional scale; for example $`t=o(\tau b_m)`$ and the divided edge error vanishes on each positive level. In this estimate one can also use the largest level of any run in place of m. At scale zero and zero scaled free variables the exterior roots give the first letter displacements. At each next positive level

```math
              W_i^\nu=-c W_{\rm out}/D_X                             \tag{7}
```

in the limit, using the adjacent edge one level farther out. For the two middle edges of an odd run the middle letter displacement in the preceding scale is zero. All these limits are nonzero, triangular and opposite on opposite arms. The equations capture every maximizing polygon: from (6) we have bounded w, then $`B_i-x_i=O(\tau)`$; successively $`w_i=O(b_j)`$ at levels at least j, including the star through $`j=m+1`$. This last induction follows by using the incident bounds in the letter equations and then (6). The limits in (7) follow, with odd real choices.

Let $`F_i`$ be the residual $`D_{\tau,w}+B_{i+1}-B_i`$ at star i after these eliminations. On a cycle this is the gradient of $`-d\mathcal V/(c\tau)`$ in the free variables. Here are uniform estimates, with $`\theta`$ small and $`v=o(b_m)`$. Write $`b`$ in the expression for L below for the nonzero limit in (7) on an edge next to the star, using the exterior root if $`m=0`$. Either orientation gives the same L:

```math
 \begin{gathered}
   K(\theta)=4A_1 x+2c/D_X,\qquad
   \sigma=\tau^2 b_m^{1-\nu}=\tau^{1+\nu^{-m}},\qquad
   L(\theta)=\frac{2c^2}{D_X^2\nu b^{\nu-1}},\\
   F_i(\boldsymbol0)=O(\tau^2),\qquad
             \sum_{j\ne i}|\partial_{v_j}F_i|=O(\tau^3),             \tag{8}\\
   \partial_{v_i}F_i=-\nu v_i^{\nu-1}
             +\tau K(\theta)+\sigma(L(\theta)+o(1))
             +O(\tau |v_i|^\nu+\tau^2|v_i|+\tau^2|\theta|)
                    \quad\text{if }K(0)=0.                         \tag{9}
 \end{gathered}
```

In the other case replace the terms after $`\tau K(\theta)`$ by $`o(\tau)`$. The exponent of the last term of (9) matters only when $`m=0`$.

To verify (8), the even part of the graph at zero stars is reflection symmetric on a given run if we hold the two exterior Y actions at the same value. Their actual difference is $`O(\tau)`$; this changes the run actions by $`O(\tau^2)`$ since the exterior roots are regular. The odd graph perturbation changes them by $`O(\tau^2)`$ also: at fixed letters the perturbation in each nonstar w is $`O(\tau |w|^2+\tau^2 |w|^{1-\nu})=O(\tau)`$, by (6), and the gradients have the extra $`\tau`$. These comparisons can be made along bounded interpolations: the scaled pivots persist, and the letter Hessian H after projecting the nonstars differs in row norm by $`o(1)`$ from the diagonal $`D_i`$, since $`\tau |w|^{1-\nu}=o(1)`$ on these edges. The direct star error is $`O(\tau^\nu)`$. For the second estimate set $`r_i=\nabla_B(D_{\tau,w}+B_{i+1}-B_i)`$ at the free star, supported on its two ends. Then

```math
     \partial_{v_j} F_i
          =\mathbf1_{i=j}D_{\tau,ww,i}+c\tau r_i^{\mathsf T}H^{-1}r_j.
                                                                    \tag{10}
```

This follows by differentiating the stationary letter equations. The expansion of the inverse around the diagonal needs at least two off-diagonal entries on exterior edges to go to a different star. These entries are $`O(\tau)`$ each; summing paths gives the row bound, since all remaining steps are bounded by a geometric series in row norm. This argument works equally on the line.

For (9), the two neighbors of the star each give in H a correction on the incident letter of

```math
                 -\frac{c\tau}{\nu b^{\nu-1} b_m^{\nu-1}}(1+o(1)).
```

Indeed the projection differentiates the w-equation with opposite leading endpoint derivatives, and $`D_{\tau,ww}\sim-\nu w^{\nu-1}`$. On all edges the unprojected second $`\Gamma`$ derivative is $`O(\tau^{\nu-1})`$. Using the diagonal $`f_i''(B_i)`$ in the inverse expansion, these two corrections therefore give the positive $`\sigma L`$ term in (10); higher products cost $`o(\sigma)`$, since the first step out of either end already costs $`O(\sigma/\tau)`$ and the full perturbation is $`o(1)`$. Also $`r_i=(-1,1)+O(\tau |v_i|+\tau^\nu)`$ on its ends. By weight,

```math
 D_{\tau,ww,i}=-\nu v_i^{\nu-1}
       +2A_1\tau(B_i+B_{i+1})+
                  O(\tau |v_i|^\nu+\tau^2|v_i|+\tau^{\nu+1}).
```

When $`K(0)=0`$, $`2A_1=-c`$, and this linear-in-letters term cancels the zero-$`\theta`$ diagonal inverse contribution at the **actual** letters, up to $`O(\tau t)`$. The difference between evaluating the remaining $`\theta`$-dependent term at the actual letters and at x is $`O(\tau^2|\theta|)`$, by analytic differentiation of the inverse diagonal. This proves the estimates. In particular $`L(0)>0`$ and, in the critical case, $`K'(0)\ne0`$ if $`g\ne0`$.

One detail of (8) at $`m=0`$ will be useful:

```math
         F_i(\boldsymbol0)=\tau^2 B(\theta)+O(\tau^3),               \tag{11}
```

where $`B(\theta)`$ is independent of the star. The two exterior Y letters have the same expansion through order one in $`\tau`$, with remainder $`O(\tau^2)`$, since both their incident edges are regular with the same limiting neighbors. Replacing them by this expansion costs $`O(\tau^3)`$ on the star. The resulting two-letter calculation has ordinary integral powers of $`\tau`$ by regular projection of the exterior edges. This proves (11), including the case of neighboring runs of length three.

**Simple roots for physical optimizers.** Use a star scale r and a parameter scale $`\eta`$. The following rules use only finitely many types:

```math
\begin{array}{c|c|c}
 \text{case}&r&\eta\\ \hline
 K(0)\ne0&\tau^{1/(\nu-1)}&1\\
 K(0)=0,\ m=0,\ B(0)\ne0&\tau^{2/\nu}&r^{\nu-1}/\tau\\
 \text{remaining critical cases}&\sigma^{1/(\nu-1)}&\sigma/\tau .
\end{array}                                                         \tag{12}
```

Thus $`r=o(b_m)`$ in every case. Put $`v_i=r V_i,\ \theta=\eta z`$ and divide $`F_i`$ by $`r^\nu`$. At $`z=0`$ and zero scale this gives independent equations

```math
                   -V_i^\nu+C V_i+B_i^*=0 .                         \tag{13}
```

The first case gives $`C=K(0), B_i^*=0`$; the second gives $`C=0,B_i^*=B(0)\ne0`$. In the last case $`C=L(0)>0`$. Indeed when $`m\ge1`$,
$`\nu(1+\nu^{-m})/(\nu-1)\le2`$; when $`m=0`$ in that case (11) has order at least three and $`2\nu/(\nu-1)\le3`$. This gives finite limits $`B_i^*`$ from (8), (11), determined by bounded windows. Off-diagonal terms disappear since $`\tau^3 r=o(r^\nu)`$. All divisions are analytic on a finite cover, by the estimates and convergent scaled equations; in particular for $`m=0`$ in the last case the $`O(\tau^2\theta)`$ part of (11) also divides. At bounded z in the two critical cases the coefficient C becomes $`C+K'(0) z`$; $`B_i^*`$ is unchanged except for a possible linear term in z in the last case at $`m=0,\nu=3`$.

All physical stationary stars are $`O(r)`$ in sup norm. Otherwise use (8)–(11) integrated from zero at a largest one: the power $`|v_i|^\nu`$ dominates all other terms, since $`\theta=kt^l=o(\eta)`$. The limiting roots used by optimizers are simple. In fact on any cycle take the box $`|v_i|\le C' r`$ for a sufficiently large fixed $`C'`$. The gradient points inward on the boundary by (13). A maximum of the constrained negative cost $`-d\mathcal V/(c\tau)`$ is interior, hence gives an admissible polygon. So every physical optimizer maximizes this constrained function over the box. Varying a single V, its limiting polynomial to maximize, after division of the difference by $`r^{\nu+1}`$, is

```math
             -V^{\nu+1}/(\nu+1)+CV^2/2+B_i^* V .
```

For $`C>0`$ a maximum is nonzero and satisfies $`B_i^* V\ge0`$ by reflection, so $`|V|^{\nu-1}\ge C`$. For $`C\le0`$ simplicity follows directly in the cases of (12). This proves the assertion uniformly by subsequences. All choices among these finitely many maximizing roots for the limiting polynomials give actual real stationary solutions by the uniform analytic convention of §2, for all sufficiently small physical scales. They need not all optimize.

### 4. Sorting and selecting a single reading

There is a continuum of possible decorated words, not a bounded-degree critical-value polynomial as in [B]. We first show how to select a single decoration which works at **all** Taylor orders. All averages in this proof are ordinary averages of cost, not logarithmic averages of weights on stationary branches.

On rational approximations include a bounded letter window large enough for the limiting polynomial in (13) in the type of each star. Order occurrences of a given type by the local intercept $`u_i=\{u+(i+1)\rho\}`$ at the crossing after its left wait. For all sufficiently large k the limiting-root labels of an optimizing solution, in that order, are monotone. Here a label means the simple limiting root whose small neighborhood contains the scaled variable.

Indeed in the notation of [D, §2], the shift from one crossing i to another $`i+h'`$, comparing sites at the same displacement from their own crossings, has ordering numerator

```math
 d(M_{i+h'}-M_i)-h'A
                  =-d(1-2e)(u_{i+h'}-u_i),
 \qquad A=d(n+\xi)
```

for the rational proportion currently in use. Here $`M_i`$ is the crossing index, not the slope M; the identity is just the prefix sum of (2). The lift correction is as in [D]; one takes the crossings indexing the excursions **after** the corresponding waits, i.e. the site convention in (4). All lifted collision positions at any common offset, after that correction, are strictly ordered accordingly. At the input cut to a starred excursion, $`I=tB_i`$ varies by $`O(t)=o(\tau r)`$ between occurrences, with r from (12). By (6),

```math
                   r_{\rm in}-r_* =c\tau(D_{\tau,\Gamma}-v_i).
```

The change of the derivative term is $`o(r)`$: the letter variations are $`O(\tau)`$, $`D_{\tau,\Gamma\Gamma}=O(\tau^{\nu-1})`$, and $`D_{\tau,\Gamma w}=o(1)`$. Thus different labels separate in this log coordinate by $`-c\tau r`$ times their ordered difference plus $`o(\tau r)`$. At least one of two successive collision positions has nonzero derivative along this coordinate at the limiting cut, by the twist coordinate pair. This identifies a fixed monotonicity direction. The argument also applies around the cyclic origin: the lifts and their comparison are those for the centered excursions, not a sorting of positions modulo one.

Consequently it suffices to use a compact polytope of cuts, at most two ordered cuts in $`[0,1]`$ for each of finitely many types. A label may be skipped, and unused types cause no restriction. Use the prescribed monotone order on each type. Every such decoration, interpreted on a rational orbit of intercepts, is admissible by §3, and in (5) one takes $`\mathcal V`$ to be the minimum over these choices. For clarity, at rational proportions one uses one starting intercept (say zero) and uniform measure on its d-point orbit, with a fixed one-sided convention on ties. Arbitrary placements of changes in an ordered finite set can be made with cuts between sites.

Pass to the fixed irrational proportion. Minimize now over the same cut polytope with Lebesgue intercept. This gives the exact reading in (5). Indeed each fixed finite decorated window uses finitely many intervals with endpoints among translates of the cuts, letter boundaries and zero. Its frequencies are continuous in proportions and cuts for Lebesgue intercept, uniformly on the compact set, and differ on the rational orbit by $`O_{\rm window}(1/d)`$. Apply the finite-window approximation of §2 and continuity of $`\beta`$. All frequencies are continuous piecewise affine in the cuts, with a finite subdivision for any fixed window: simply take the order of those endpoints modulo one. If one side has no stars it uses a one-point polytope.

At both tables we can now read, successively, $`\beta(v),\beta'_+(v),\ell,a,\nu`$, as in [A, §3]. The leading term of $`\mathcal V`$ is $`-(1-\rho)a_X'-\rho a_Y'`$. The tangent correction is [A, (14)], still strictly nonzero for $`M=1`$ because $`\rho>0`$: the $`X,Y`$ transitions have nonzero limiting difference. The comparison with the transverse error $`O((1+k)t)`$ distinguishes contact. Thus both are tangent with the same $`\nu`$. The errors in $`\mathcal V`$ still satisfy (1) with k for n.

Take a common fractional scale $`u'=\tau^{1/L'}`$ and $`z'=\theta/\tau`$; the charts of (12) and [A, (11)] are analytic in these variables. In fact $`\eta\ge\tau`$ for small positive $`\tau`$. Each coefficient of the averaged analytic series uses a finite window, hence is continuous piecewise affine as just proved. On the physical arc $`z'=k(u')^{L'(\nu l-1)}`$, group powers of $`u'`$ and within each power order the finite polynomial in k by decreasing degree. The remainder after degree i in $`u'`$ is uniformly $`O_i((1+k)^{i+1}|u'|^{i+1})`$, by the analytic bound on a disk of radius a small constant divided by $`1+k`$.

For any finite truncation to full powers through i, a lexicographic minimum of the ordered coefficients minimizes this polynomial reading for all sufficiently large k. Indeed take a finite common polyhedral subdivision; the minimum is attained on the finite list of vertices where the assertion follows by dominance, and the coefficients at a lexicographic minimum agree with those at such a vertex. The nested compact sets of lexicographic minimizers have nonempty intersection. Fix one point in that intersection on each table. Its analytic reading agrees to all orders with the optimized data along the physical arc. By (1) the two resulting analytic series agree: different monomials grouped into the same power give different k degrees. Henceforth we continue **these fixed readings**, not a minimum. In particular the average at every step uses fixed probabilities of finite decorated words. The two decorations need not agree.

### 5. Freeing the first two displacements

The coefficient of $`\tau z'`$ now gives the same nonzero g: the only term is

```math
             \frac{g}{l+1}\big((1-\rho)(a_X')^{l+1}
                                         +\rho(a_Y')^{l+1}\big)
```

by stationarity at the limiting waits and the fixed leading edge values. We continue from $`\theta=\tau z'`$ to small fixed nonzero $`\theta`$. At $`M=\mu`$ on the other table use the negative opening side of [A, §4] (equivalently [B, §4]); its small edges are simple there.

Here are details for (12). In the first case simply vary $`\theta`$ near zero. In either critical case start at $`\theta=0`$, use $`\theta=\eta z`$, and follow a bounded complex path in z to a sufficiently large fixed modulus in the intended direction. The limiting equations from (13) have finitely many discriminant points: their linear coefficient has nonzero slope and their constant term is at most affine, so at infinity the roots, scaled by $`z^{1/(\nu-1)}`$, approach distinct roots including zero. Start on the chosen simple sheets, detouring around any exceptional points. If the other table uses a smaller $`\eta`$, take the smaller transition first; if the scales agree avoid the union of the exceptional sets. The regular $`M=\mu`$ transition at scale $`\tau`$ can be taken first or simultaneously: its limiting right sides on the intended ray are strictly negative, and detours there can be taken arbitrarily small. In particular these roots keep their real continuation at the end.

Between a large multiple of $`\eta`$ and small fixed $`|\theta|`$, rescale v by $`r'=(\tau\theta)^{1/(\nu-1)}`$, with consistent complex powers. Then $`r'/b_m\to0`$ as $`\tau\to0`$. After division by $`(r')^\nu`$ the limiting equation as $`\theta,\eta/\theta\to0`$ is

```math
                         -V^\nu+K'(0)V=0.
```

Indeed (8), (11) give $`F_i(\boldsymbol0)=O(r^\nu(1+|\theta|/\eta))`$; the derivative errors in (9), (10) are negligible on this scale, since $`\sigma\le \tau\eta`$ and $`\tau^2 |r'|/|\tau\theta|=o(1)`$ for $`|\theta|\ge\eta`$. These are convergent scaled implicit equations. For instance use $`\theta,\eta/\theta`$ with fractional powers, substitute for $`\tau`$ by the power defining $`\eta`$; bounded Laurent quotients with possible poles only on the coordinate axes have removable poles, equivalently by the coefficient estimates. The simple limiting roots give the matching at large fixed $`|z|`$, then the continuation to small fixed $`\theta`$. At fixed $`\theta`$ these are just the ordinary charts with $`K(\theta)\ne0`$, stars scaled by $`\tau^{1/(\nu-1)}`$. Only the exterior Y roots matter at first order; they keep their original signs.

At fixed $`\theta`$ write

```math
       h_\theta(X)=\log(-X)+g\theta X^l,\qquad
       \xi'=y/x,\quad \xi'_0=\mu^{1-2e},\qquad
       g\theta x^l=\frac{\log(\xi'/\xi'_0)}{1-(\xi')^l}.             \tag{14}
```

The term at order $`\tau`$ after the leading wait values, divided by $`-\nu |x|^{1+1/\nu}/(\nu+1)`$, is

```math
  c\big((1-2\rho)|1-M|^{1+1/\nu}
            +\rho|\xi'-M|^{1+1/\nu}+\rho|1-M\xi'|^{1+1/\nu}\big).
```

Indeed the interior changes of actions affect the wait only at second order and higher waiting coefficients cost $`O(t)`$. Choose a real interval on the specified side. The finite nonzero branch points of this expression in $`\xi'`$ are $`M,1/M`$, adding at coincidence, so $`M=1`$ on both tables; c is common. This is the same branch test as [B, §4].

Replace each $`\log(-a_i')`$ in the waits by $`\Lambda_i=h_\theta(x_i)`$, allowing $`x,y,\theta`$ independent. We have equality of the two fixed readings on an open patch for this new problem. Indeed each fractional Taylor coefficient in $`\tau`$ is algebraic in these variables by the finite-window recursion: the logarithm in the wait becomes $`\log(B_i/x_i)`$, with algebraic Taylor coefficients at $`B_i=x_i`$; all scaled leading roots are algebraic, and the frequencies are constants. Under

```math
        x_i\mapsto a'x_i,\quad \theta\mapsto(a')^{-l}\theta,
                      \quad t\mapsto t/a',\qquad a'>0
```

the cost scales by $`a'`$, since unscaled actions and T stay fixed. Thus each coefficient is homogeneous. After division by its power of $`|x|`$ it is algebraic in $`\xi',g\theta x^l`$, which are algebraically independent along the arc (14) by logarithmic monodromy at zero. A nonzero algebraic germ cannot vanish there, by using the nonzero constant term of a minimal equation. Convergence proves the assertion.

This completes the reduction to independent displacements. [Continue to §§6–8](an-irrational-mark-and-the-local-geometry-of-a-billiard-connection-part-ii.md) for the fold construction, localization and recovery of the germ.
