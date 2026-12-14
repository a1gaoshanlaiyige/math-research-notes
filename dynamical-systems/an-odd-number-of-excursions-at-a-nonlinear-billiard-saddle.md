# An odd number of excursions at a nonlinear billiard saddle
## Two independent displacements from a single length sequence

*Research draft. Not externally refereed or formally verified.*

> **导读**　测一个有理方向附近的极大周长，固定离开周期轨又回来的次数，每次停留圈数相同，只有一次多一圈或少一圈。上一篇把偶数次远行做到了任意无穷子列。这一篇补上所有奇数次，最少三次。仍要求原双曲周期轨有非线性项，并有两项唯一性；不要求接轨横截，也不要求所测多边形本身唯一或双曲。识别的是局部解析辛动力学，不是整张桌子的形状。
>
> 奇数次时，最里边有一条落单的边，可能分裂成多个解。我们不猜哪一支获胜。先把各支的值装进一个多项式，再从一列数据解开两个原本绑在一起的位移。于是可以把一类动作的均值和另一个动作分别固定，读出原周期轨的全部正规形及正反两个方向的势之和。三次远行时，还可直接读出两个动作之差的平方。更多远行时要追踪一侧变化穿过短边传到中间的量。

### 1. The result

For a bounded strictly convex planar billiard with regular real analytic boundary let $`L_{P,Q}`$ be the maximum perimeter of a Q-step polygon of winding P. Use a positive period-one parameter with lifted increments in $`[0,1]`$, and the convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$. Use the setting of [N, *One sparse sequence at a nonlinear billiard saddle*](one-sparse-sequence-at-a-nonlinear-billiard-saddle.md), §1. Thus at a reduced $`p/q\in(0,1)`$:

* The maximizing periodic orbit is unique up to shift and is hyperbolic.
* The increasing minimizing connection is unique modulo time and lift. With the maximizing sites $`a_j`$ in increasing order, $`a_{j+q}=a_j+1`$, these minimizers go from $`a_{jp}`$ to $`a_{1+jp}`$ in phase j, removing the lift p and subtracting $`q\beta(p/q)`$ per q steps as in [N].

Choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. Fix one odd $`d\ge3`$ and one sign $`\sigma=\pm1`$. Put

```math
  A_n=dn+\sigma,\qquad P_n=pA_n+dh,\qquad Q_n=qA_n+db .             \tag{1}
```

**Theorem 1.** Consider two tables as above. Assume that on at least one the exponent function of the original q-return in hyperbolic normal form is not constant. Suppose on one unbounded set of positive integers n,

```math
 L_{P_n,Q_n}-\widetilde L_{P_n,Q_n}=O_C(e^{-Cn})\qquad
                               \text{for every }C>0 .                \tag{2}
```

Then the marked analytic symplectic germs along the periodic and connecting orbits agree up to overall reversal, in the sense of [N, Theorem 1]. In particular exact equality of those lengths suffices.

Together with [N] this gives every fixed $`d\ge3`$. No stability data or further markings tending to the individual markings in (1) are needed. Reversal means an anti-symplectic conjugacy to the inverse rather than a symplectic conjugacy to the map. The conclusion is not a reconstruction of the whole table. We use [N] including its local comparison estimates and [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md), §§2–3, 8. No priority claim is intended.

### 2. Leaving one variable free

We recall [N, §§2–3]. Write the return as

```math
 (X_0,Y_0)\mapsto(X_0 e^{-\Phi(I)},Y_0 e^{\Phi(I)}),\quad I=X_0Y_0,
 \quad \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\qquad
 \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

At a common sufficiently long cut $`(-Rq,Rq+b)`$ the excursion takes $`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$; $`dS=r\,dI+s\,dJ`$. At the connecting point $`I=J=S=0,\ r=r_*,\ s=s_*`$, where by gauge $`r_*=s_*`$; set $`a=-e^{r_*+s_*}`$ and $`\widehat S=S-r_*I-s_*J`$. At transversality S is regular in the two actions; then put $`\nu=1`$. Otherwise use [N, (3)], with $`\nu\ge3`$ odd and $`c,M>0`$:

```math
 J=MI+c^{-\nu}(s-s_*)^\nu+O(I^2,I(s-s_*),(s-s_*)^{\nu+1}),\quad
 r=r_*-M(s-s_*)+O(I,(s-s_*)^2).
```

We take $`M\le1`$ by reversal. Write

```math
 e=\mathbf1_{\{\sigma=-1\}},\quad k=n-2R-e,\quad
 t=\mu^k,\quad\tau=t^{1/\nu},\quad
 e_i=e\ (0\le i<d-1),\quad e_{d-1}=1-e,\quad a_i'=a\mu^{e_i}.
```

Use cyclic indices. For these balanced waits $`k+e_i`$, the value of excess negative perimeter is

```math
 \begin{split}
 -L_{P_n,Q_n}-Q_n\beta(p/q)-d\beta'_+(p/q)/q&=t\mathcal V,\\
 \mathcal V&=\operatorname{stat}\sum_i\{f_i(X_i)-s_\tau(X_i,X_{i+1})\},\\
 f_i(X)&=X(\log(X/a_i')-1)+(T+e_i)\Omega(tX)/t,\\
 s_\tau(X,Y)&=\widehat S(tX,tY)/t .
 \end{split}                                                       \tag{3}
```

The first line is for the maximizing branch, $`T=k`$. At a singular projection take the stationary expression before eliminating the auxiliary variables. The telescope and localization are [S, (5)–(6)]; a balanced competitor suffices to force these waits by strict discrete convexity there. For transversality and $`M<1`$ the existence and the scaled estimates of [N, §§2–3] do not use evenness: there is at most one small edge, and in the case $`M=\mu`$ its two neighbors have nonzero negative limiting roots. We supply the argument at $`M=1`$.

Let l be the least positive order of a nonconstant term in either exponent function, and write $`\Phi(I)=\ell+g I^l+O(I^{l+1})`$, initially allowing g zero on one table. Use $`\theta=Tt^l`$ as an independent small variable. At zero scale the actions $`x_i`$ and diagonal pivots satisfy

```math
 \log(x_i/a_i')+g\theta x_i^l=0,\qquad
 D_i=(1+lg\theta x_i^l)/x_i .
                                                                    \tag{4}
```

Write $`x,D`$ at the repeated positions and $`y,D_y`$ at the exceptional one.

At $`M=1`$ use the symmetric generator [N, (16)], in $`\Gamma=X+Y,\ (s-r)/2=c\tau w`$:

```math
 \begin{split}
 s_\tau&=c\tau\operatorname{stat}_w\{D_\tau(\Gamma,w)+w(Y-X)\},\\
 D_\tau&=-w^{\nu+1}/(\nu+1)
             +\tau(A_1\Gamma w^2+A_2w^{\nu+2})+O(\tau^2).
 \end{split}                                                       \tag{5}
```

Here $`D_\tau`$ is the rescaling of $`\widehat S-(s-r)(J-I)/2`$ by $`ct\tau`$; an order-j coefficient has weight $`\nu+1+j`$ with weights $`\nu,1`$ on $`\Gamma,w`$. Reversal replaces w by $`-w`$ in the generator.

Write $`d=2m+3`$. The two edges involving y have level zero. Give the other edges in order the levels

```math
              1,\ldots,m,\star,m,\ldots,1 ,
```

where the star is edge m and is alone when $`m=0`$. Define

```math
 \beta_j=\tau^{\zeta_j},\qquad
 \zeta_j=(1-\nu^{-j})/(\nu-1),\qquad
 \beta_j^\nu=\tau\beta_{j-1}\ (j\ge1),\qquad
 \alpha=\tau^{1/(\nu-1)}=o(\beta_m).
```

Leave $`w_m=v`$ free with $`v/\beta_m`$ small. Eliminate everything else. If $`n_i`$ is the largest $`\beta_j`$ among the incident nonstar edges, the substitutions

```math
 X_i=x_i+\tau n_i U_i,\qquad w_i=\beta_j W_i\quad(i\ne m)
```

give analytic equations in $`\tau^{1/\nu^m},\theta,v/\beta_m`$ after division as in [N, (7)–(9)]. In detail, divide the X equations by $`\tau n_i`$; the incident w terms are $`c(w_{i-1}-w_i)/n_i`$ and the pivot is $`D_i`$. Higher terms vanish in the limit, since $`t/(\tau\beta_m)\to0`$ and $`D_{\tau,\Gamma}=O(\tau w^2+\tau^2)`$. On a level $`j>0`$ the edge equation divides by $`\beta_j^\nu`$ after canceling x; the errors from $`D_{\tau,w}+w^\nu`$ divide with zero limit. At $`v/\beta_m=0`$ and zero scale, the level-zero roots are the real $`(x_{i+1}-x_i)^{1/\nu}`$. The remaining limits satisfy

```math
                  W_i\to b_i,\qquad b_i^\nu=-c b_o/D,               \tag{6}
```

where o is the unique neighbor one level farther out. Successive pairs are nonzero and opposite. These triangular pivots give the implicit solution. Every physical approaching balanced solution enters it: the bound of [S, Lemma 2] by induction gives $`O(\beta_j)`$ at levels at least j, counting the star through $`j=m+1`$, since its neighbors have level m. Indeed the X errors from $`a_i'`$ are $`O(\tau(|w_{i-1}|+|w_i|)+(1+k)t)`$, and the edge error is $`O(\tau|w_i|+t)`$ by weight in (5). Thus $`v=o(\beta_m)`$ and the nonstar limits follow by (6).

Write $`\mathcal J(v)=-\mathcal V(v)/(c\tau)`$ for the constrained value. Let H be the Hessian in X of the expression in (3) after eliminating only the nonstar w variables. Let r in the next display denote a column vector, the X-gradient at fixed v of the star equation $`D_{\tau,w}(\Gamma_*,v)+X_{m+1}-X_m`$, where $`\Gamma_*=X_m+X_{m+1}`$. It tends to the entries $`(-1,1)`$ there and zero elsewhere. We have

```math
 \begin{aligned}
 \mathcal J_v&=D_{\tau,w}(\Gamma_*,v)+X_{m+1}-X_m,\\
 \mathcal J_v(0)&=O(\tau^2),\\
 \mathcal J_{vv}&=D_{\tau,ww}(\Gamma_*,v)+c\tau r^{\mathsf T}H^{-1}r
           =-\nu v^{\nu-1}+\tau(K+o(1)),\qquad
 K=4A_1x+2c/D .                                                     \tag{7}
 \end{aligned}
```

Indeed $`D_{\tau,ww}\sim-\nu w^{\nu-1}`$ off the star, with $`\tau\beta_m^{1-\nu}=o(1)`$, so $`H\to\operatorname{diag}(D_i)`$ by [N, (17)–(18)]. At $`v=0`$ the even generator alone gives zero derivative by reversal. Adding its odd part changes the actions by $`O(\tau^2)`$: the projected gradient of the change is $`O(\tau+\tau^2\beta_m^{1-\nu})=O(\tau)`$ by [N, (18)], since the first correction is a multiple of $`\tau w^{\nu+2}`$; the X equations supply another $`\tau`$. The explicit change on the star in the first line is $`O(\tau^2)`$. This proves (7), uniformly on compact interpolations preserving (5).

Hence every small root in this regime has $`v=O(\alpha)`$. The equation at $`v=\alpha V`$ divides analytically by $`\tau\alpha`$ in $`u=\tau^{1/L}`$, with L a common multiple of $`(\nu-1)\nu^m`$, and has limit

```math
                           -V^\nu+K V=0 .                           \tag{8}
```

This follows from (7) by integration, or from the convergent series in u, uniformly on bounded complex V sets. There is a real root by opposite signs at large fixed endpoints. This gives the balanced competitor at the physical parameters without any simplicity assumption at the star.

### 3. Separating the two displacements

As in [N, (4)–(5)], the balanced asymptotic $`\mathcal V\sim-\sum a_i'`$ recovers $`\beta(p/q),\beta'_+(p/q),\ell,a`$ in order from (2) and (3). At transversality the error in the scaled value is $`O((1+k)t)`$; at tangency the next term is

```math
     -\tau\sum_i \frac{c\nu}{\nu+1}
                     |a'_{i+1}-Ma_i'|^{1+1/\nu}
```

by [S, (13)], also at the star by (5), (7). This determines the case and $`\nu`$.

We explain how to pass to independent parameters even if (8) has a multiple root. On a large fixed circle in V, the divided equation is nonzero and encloses $`\nu`$ roots with multiplicity, for all small $`u,\theta`$. The monic polynomial on their critical **values** $`\mathcal V`$ has analytic coefficients there, by the contour integrals for power sums, since (3) is analytic on the constrained charts. In the cases without a star use the single value from [N, Lemma 2], analytic first in $`u,z=\theta/\tau`$ at zero, enlarging L as necessary. Use $`u,z`$ for both tables.

The resultant of the two value polynomials vanishes identically. Indeed one factor in the product of pairwise differences satisfies (2) after division by t, and the rest are bounded. For $`\nu\ge3`$, substituting $`z=k\tau^{\nu l-1}`$ in a nonzero analytic series gives a nonzero first polynomial in k times a fixed power of u, by the argument of [N, §3]. For transversality use $`\theta=k t^l`$ directly instead of z. Consequently at small fixed parameters there is always at least one common value. At $`\theta=\tau z`$ compare the terms through order $`\tau`$ at tangency. The only z-dependent part of the coefficient is

```math
                         zg\sum_i(a_i')^{l+1}/(l+1).
```

This follows from stationarity of the leading waits and (4); the graph limits at order $`\tau`$ are independent of z even on a vanishing edge. Thus g agrees and is nonzero. At transversality [N, Lemma 2] gives the same conclusion directly.

Continue the vanishing resultant to small fixed $`\theta`$ as $`t\downarrow0`$, choosing the side in [N, §3] if either $`M=\mu`$; its continuation at that edge uses only the sign of the two regular neighbors. The coefficient at order $`\tau`$ on any star branch is again independent of the branch. As in [N, (10)], set

```math
 \rho=y/x,\qquad \rho_0=\mu^{1-2e},\qquad
 z_0=g\theta x^l=\frac{\log(\rho/\rho_0)}{1-\rho^l},\qquad
                         D^{-1}=\frac{x}{1+l z_0}.                  \tag{9}
```

The ratio ranges over an open interval. At tangency the normalized coefficient has branch set $`\{M,1/M\}`$ from the two exceptional edges, with addition at coincidence, so [N, §3] recovers M and c. At transversality or $`M<1`$, [N, §4 and end of §8] now apply verbatim: only the two distinct repeated vertices next to y and the regular comparison interval are used, not parity. This proves those cases.

Henceforth $`M=1`$. On a smaller open interval, K on each table is nonzero by (7), (9). In (8) all roots are simple there, including zero. One fixed pair of branches has identical values as analytic functions of u and $`\theta`$, since the product of all differences vanishes. The branches may be complex. We need not select a real maximum on this interval.

**Lemma 2 (independent displacements).** On these branches the values agree also for the waits

```math
 f_i(X)=X(\log(-X)-1-\Lambda_i)+(T+e_i)\Omega(tX)/t,\quad
 \Lambda_i=\log(-x_i)+g\theta x_i^l,\qquad T=\theta/t^l,            \tag{10}
```

where now the repeated $`x_i=x<0`$, the exceptional $`x_i=y<0`$, and $`\theta`$ vary independently in an open set. For each small positive t, equivalently, the repeated displacement $`\Lambda`$, exceptional displacement $`\Lambda_*`$, and T are independent there.

**Proof.** At the parameters in (4), (10) is the original formula. All the scaled charts persist with the stated leading actions and pivots. Every coefficient in u is algebraic in $`x,y,\theta`$ on the chosen patches. Indeed the log in (10) combined with its displacement is $`\log(X/x_i)-g\theta x_i^l`$, so its coefficients at $`x_i`$ are algebraic. All initial roots and all subsequent linear systems in §2 are algebraic, using the simple roots of (8) on this interval. The coefficient of $`\tau^s`$ in $`\mathcal V`$, allowing fractional s, is homogeneous of degree $`1+s/\nu`$ under

```math
                       (x,y,\theta)\mapsto(ax,ay,a^{-l}\theta)
```

for a positive scaling a near one. Here a denotes just a dilation. Indeed simultaneously changing $`t\mapsto t/a`$ leaves all unscaled actions and T unchanged and multiplies (3) by a. The scaled graph roots transform by the corresponding positive scalings and remain on the same branches.

After division by $`|x|^{1+s/\nu}`$ the coefficient difference is therefore algebraic in $`\rho,z_0`$. The latter are algebraically independent on (9), by the infinite monodromy of the logarithm. A nonzero algebraic germ cannot vanish along this arc: the nonzero constant term of a polynomial of minimal degree after clearing denominators would vanish there. Thus all coefficient differences vanish identically. Convergence proves the first assertion. The last one follows from the nonzero derivatives $`D,D_y`$ in (4). $`\square`$

### 4. Forcing the repeated actions to coincide

Let $`r=d-1`$ in this section. At fixed small t the derivatives in $`\Lambda,\Lambda_*,T`$ give the common quantities

```math
       A=\frac1r\sum_{i<r} X_i,\qquad Y=X_r,\qquad
                           \sum_{i=0}^r\Omega(tX_i) .               \tag{11}
```

The first two use factors $`-1/r,-1`$, the third a factor t. The actions and exceptional-edge graph roots are stationary, as is the star variable. The map from $`x,y,\theta`$ to $`A,Y,\theta`$ is near the identity with its first derivatives, by the convergent charts. Consequently at fixed small t we can prescribe $`A,Y,\theta`$ in a common complex neighborhood. We choose a real base point there at nonzero small $`\theta_0`$. Use

```math
                            \lambda=1/\theta .
```

We will continue equalities from $`\lambda_0=1/\theta_0`$ to zero, without presuming continuation of a chosen simple root.

For $`i<r`$, subtract the mean of the r repeated X equations and multiply by $`\lambda`$. Write $`\Pi`$ for subtraction of this mean and $`m_i`$ for the X derivative of the sum of the graph potentials, using the auxiliary form on edges between repeated vertices. These equations are

```math
 \Pi\left\{ \frac{\Phi(tX_i)-\ell}{t^l}
       +\lambda[\log(-X_i)+e(\Phi(tX_i)-\ell)-m_i]\right\}=0,
 \qquad\frac1r\sum_{i<r}X_i=A .                                    \tag{12}
```

Keep all $`r-1`$ internal w variables free near zero. On the other two edges use the analytic simple roots with limiting values $`\pm(Y-A)^{1/\nu}`$, with the sign for each orientation as in (5). The $`m_i`$ are $`O(\tau)`$. At $`\tau=0`$ the solution $`X_i=A`$ has pivot $`lg A^{l-1}+\lambda/A`$ on the mean-zero subspace. Use a compact path from $`\lambda_0`$ to zero avoiding the one forbidden number at the base point, and then small common parameter neighborhoods along it. The implicit solutions near A agree on overlaps, uniformly for small $`\tau`$, by uniqueness there. At $`\lambda=0`$ we have $`X_i=A`$ exactly, for all internal w near zero.

The remaining equations have form

```math
               w_i^\nu=G_i(w;\tau,A,Y,\lambda),\qquad G_i=O(\tau)    \tag{13}
```

by (5) and (12). We give the elementary continuation argument. For any scalar observation H analytic on the charts before (13), we have a monic polynomial with coefficients analytic along the path, vanishing at every H-value from small solutions of (13). Moreover, if H at $`\lambda=0`$ is independent of w, the polynomial there is a power of the corresponding linear polynomial.

Indeed on a fixed sufficiently small polydisc take the absolutely converging series norm, the sum of absolute coefficients times the radius to their total degree. Decompose each series f as

```math
               f=P f+\sum_i w_i^\nu Q_i f
```

by removing the first offending power from each monomial not in the box with all exponents below $`\nu`$; P retains that box. These operators are bounded. The operator $`B=\sum_i G_i Q_i`$ has norm less than one for small $`\tau`$, by analyticity on a larger polydisc and (13). At a solution, f equals $`P(1-B)^{-1}f`$ in value, by iteration. Form the square matrix whose row for a box monomial M consists of the coefficients of $`P(1-B)^{-1}(HM)`$. The monomial evaluation column is a nonzero eigenvector, with eigenvalue H. The characteristic polynomial works, and for constant H this matrix is scalar. Only these implications are needed.

Apply this on each table to the last expression in (11). The resultant vanishes near $`\lambda_0`$, and thus at zero. Hence

```math
                 r\Omega(tA)+\Omega(tY)
                        =r\widetilde\Omega(tA)+\widetilde\Omega(tY).
```

Varying Y gives equality of the two analytic waiting primitives, since both vanish at zero. In particular $`\Phi=\widetilde\Phi`$.

Now use the exceptional X equation. Its graph force is the same near $`\lambda_0`$ by (10)–(11), since $`\Lambda_*`$ is the same. Apply the same scalar argument to this force. At zero it gives

```math
       \partial_Y\{s_\tau(A,Y)+s_\tau(Y,A)\}
                    =\partial_Y\{\widetilde s_\tau(A,Y)+
                                       \widetilde s_\tau(Y,A)\}.
```

In fact

```math
                  s_\tau(A,Y)+s_\tau(Y,A)
                       =\widetilde s_\tau(A,Y)+\widetilde s_\tau(Y,A).
                                                                    \tag{14}
```

To see this, each coefficient of the sum is an even Laurent polynomial in $`w_0=(Y-A)^{1/\nu}`$ with polynomial coefficients in $`A+Y`$. This follows recursively from (5) by division by $`-\nu w_0^{\nu-1}`$; transposition negates $`w_0`$. A zero derivative in Y is a Laurent identity, so also holds after interchanging A and Y. Both derivatives vanish and the homogeneous degree in the action scale is positive, proving (14).

### 5. Three excursions

If $`d=3`$, write the repeated actions as $`A-h,A+h`$. By (11) and equality of $`\Omega`$ we have $`h^2=\widetilde h^2`$: the derivative in $`h^2`$ of

```math
           \Omega(t(A-h))+\Omega(t(A+h))
```

divided by $`t^{l+1}`$ tends at small t and h to $`lg A^{l-1}\ne0`$. After a possible overall reversal, h agrees as an analytic germ.

First suppose h is not identically zero. It must vary with $`\theta`$ at fixed $`A,Y,t`$ on some open patch. Otherwise (5) fixes the star v locally as well, since $`D_{\tau,w}(2A,v)=-2h`$ and the left side is nonconstant in v. Subtracting the two repeated log equations, the only varying term is then T times

```math
                     \Phi(t(A+h))-\Phi(t(A-h)).
```

This is nonzero for small nonzero h by (4) and the nonzero g. Thus $`A-h,A+h,Y`$ vary on an open set. Equality of the exceptional graph forces there gives, with $`F=s_\tau-\widetilde s_\tau`$,

```math
                  F_2(A+h,Y)+F_1(Y,A-h)=0 .                        \tag{15}
```

Differentiation gives zero mixed derivative on the regular projections. Here and below moving the arguments by $`o(1)`$ stays on their chosen simple-root patches.

If $`h=0`$ identically, v is locally independent of Y at fixed A by its equation on the star. This holds on both tables. Subtraction of the two repeated equations gives $`F_1(A,Y)-F_2(Y,A)`$ independent of Y: the other terms are the two star forces on the two tables. Differentiating this in Y and (15) in A again gives zero mixed derivative.

For clarity we spell out the ensuing gauge argument, also used at the end. Normalize the odd part of $`D_\tau`$ by setting the coefficient of $`\Gamma^{j-1}w^\nu`$ to zero at weight $`j\nu`$ for $`j\ge2`$, as in [N, §5]. These are ordinary gauges, adding a primitive difference in the actions; they preserve (14) and zero mixed derivative. They can first be applied to arbitrary finite order. The first generator difference, say $`\tau^j P`$, would give $`c\tau^{j+1}P(A+Y,w_0)`$ as first projected difference by stationarity in (5). By (14), P is odd. If p is its minimum w-power, then p is odd and $`p\ne\nu`$ by normalization. The first derivative in A near $`w_0=0`$ has a leading nonzero term proportional to $`w_0^{p-\nu}`$, so cannot be independent of Y. This contradicts the mixed derivative conclusion, by Laurent continuation. Thus all normalized coefficients agree. The passage to convergent gauges is recorded in §9.

### 6. Constrained comparison for five or more excursions

Assume $`m\ge1`$. Work at fixed x, y in our patches and vary $`z_0=g\theta x^l`$ freely. In particular

```math
                D^{-1}=x/(1+l z_0)
```

is an independent variable. Use the normalization of §5. All comparisons are through finite orders and preserve the values, since the gauges telescope. They also preserve the limiting star root in (8), because the change in v due to a gauge vanishing at zero is $`O(t/\tau)=o(\alpha)`$. The coefficient $`A_1`$ in (5) is common by (14): the first correction at the two regular edges detects its even part by simple projection.

For directions P,Q added to the generator, let $`g_\tau(P)`$ be the X-gradient of the sum of the projected P terms with v fixed. Off the star its edge formula is [N, (18)]; on the star it is $`P_\Gamma(1,1)`$. Put

```math
 \begin{split}
 Z(P)&=c\tau H^{-1}g_\tau(P),\qquad
 L_P=P_w(\Gamma_*,v)+r^{\mathsf T}Z(P),\\
 \mathcal M(P,Q)&=-\sum_{i\ne m}\frac{P_w Q_w}{D_{\tau,ww}}
                           +g_\tau(P)^{\mathsf T} Z(Q).
 \end{split}                                                       \tag{16}
```

The constrained first variation of $`\mathcal J`$ is the sum of P, its v derivative is $`L_P`$, and the constrained mixed variation is $`\mathcal M`$. This follows by direct differentiation or [N, (18)–(19)]; $`Z(P)`$ is the displacement of X. We use these on $`v=O(\alpha)`$. The last expression is $`O(\beta_m^{1-\nu})=o(1/\tau)`$ for bounded analytic tests. On a simple critical branch the full mixed variation is

```math
                      \mathcal M(P,Q)-L_P L_Q/\mathcal J_{vv}.        \tag{17}
```

We first match the squares of the limiting roots in (8). The two constrained $`\mathcal J(0)`$'s differ by $`O(\tau^2)`$, and their difference divided by $`\tau^2`$ has a limit independent of D. Indeed the even discrepancy starts at order two and is evaluated at the limiting edges. For the odd discrepancy use the rectangle of [N, §4, fact 3]: the constrained value at zero is fixed by reversing the odd generator, so after changing the even part the remaining difference is twice the average mixed derivative along the half-sum and half-difference of the two odd parts. Both start at order at least one. If both start at one, the tests are multiples of $`w^{\nu+2}`$ to leading order. Then in (16) only the regular edges of the first sum contribute to the limit, the gradients being bounded and the $`O(\tau)`$ corrections costing $`o(1)`$. Otherwise the above crude bound suffices.

For a limiting root b of (8), integration of (7) gives

```math
 \mathcal J(v)-\mathcal J(0)=\tau\alpha^2
            \left\{\frac{\nu-1}{2(\nu+1)}K b^2+o(1)\right\}.         \tag{18}
```

When $`\nu>3`$, the scale exceeds $`\tau^2`$ by an unbounded factor. When $`\nu=3`$, a nonzero b gives $`K b^2=K^2`$, nonconstant in $`D^{-1}`$. Thus identical values force identical $`b^2`$ in all cases. After reversal when needed we match b. When $`b=0`$, (7) implies $`v=O(\tau)`$. Each selected branch is simple in the divided equation and persists on all compact interpolations with fixed $`A_1`$.

**A consequence of (14).** Use a segment to change the even part, followed by the odd rectangle described above. Write the half-sum and half-difference of the odd parts as $`\tau^j P_\tau,\tau^{k'}Q_\tau`$, where $`P_\tau=P+O(\tau), Q_\tau=Q+O(\tau)`$, and leading terms are nonzero. If one direction is formally absent, (14) forces equality of the even parts, since a first even discrepancy would survive in the sum on the regular projections. Thus it suffices to treat finite j and $`k'`$. Write

```math
 P=p_0(\Gamma) w^p+\cdots,\quad Q=q_0(\Gamma) w^q+\cdots,\quad
 b_p=p p_0(2x)/\nu,\quad b_q=q q_0(2x)/\nu .                        \tag{19}
```

Now p and q denote minimum w-powers, odd and distinct from $`\nu`$, with $`b_p b_q\ne0`$; the leading coefficients are monomials.

The even discrepancy cannot start below $`j+k'`$, by applying the same rectangle to the sum of the two regular projections in (14) at fixed A,Y. The mixed variation of one projected term divided by $`c\tau`$ there is $`-P_w Q_w/D_{\tau,ww}`$. Thus, writing the even discrepancy as $`\tau^{j+k'}(R+O(\tau))`$, we obtain the Laurent identity

```math
                 R+C=0,\qquad C=\frac{2P_w Q_w}{\nu w^{\nu-1}},
                      \qquad p+q\ge\nu+1.                           \tag{20}
```

Indeed both terms are even and the leading evaluation covers an open set in $`\Gamma,w`$. The inequality follows because R is polynomial. The identity does not use the star equation.

We record estimates for the last three sections. Denote by $`h_i`$ the common limiting magnitude at level i times $`\beta_i`$ for $`1\le i\le m`$; powers of $`h_i`$ will have even exponents. In particular $`w\sim\pm h_i`$ there. For an odd polynomial P with $`p<\nu`$, (16) and [N, (18)] give, on $`v=O(\alpha)`$,

```math
                 Z(P)=O(\tau\beta_m^{p-\nu}).
```

On the $`v=O(\tau)`$ branch one has

```math
 L_{P_\tau}=\mathbf1_{\{p=1\}}p_0(2x)
                 -2c\tau b_p h_m^{p-\nu}/D
                 +o(\tau\beta_m^{p-\nu}).                          \tag{21}
```

The two innermost gradients are $`b_p h_m^{p-\nu}(-1,1)`$ on their two **disjoint** pairs of vertices to leading order. The star tests the two inner entries with signs $`(-,+)`$. The direct error is $`O(\tau)`$, and an $`O(\tau)`$ gradient correction costs $`O(\tau^2\beta_m^{1-\nu})=o(\tau)`$.

For $`q>\nu`$ put

```math
 B_Q=\partial_1[Q(X+Y,(Y-X)^{1/\nu})]_{(x,y)},\qquad
                Q_\tau=Q+\tau Q_1+O(\tau^2),\quad A_Q=(Q_1)_w(2x,0).
```

Here $`B_Q`$ is not identically zero: the skew projection would otherwise be independent of X and vanish on the diagonal, forcing Q zero. The argument of [N, (26)] gives, for $`v=O(\alpha)`$,

```math
 \begin{split}
 Z_i(Q)&=O(\tau n_i),\qquad
 Z_0(Q)\sim-c\tau B_Q/D,\qquad Z_{d-2}(Q)\sim c\tau B_Q/D,\\
 r^{\mathsf T}Z(Q)&\sim
       \frac{2c\tau B_Q}{D}
             \prod_{i=1}^m \frac{-c\tau}{D\nu h_i^{\nu-1}}
                              \asymp_{\rm abs}\tau\beta_m .         \tag{22}
 \end{split}
```

Here and below restrict to a subinterval with nonzero indicated factors, and comparison in absolute value allows complex quantities. To verify the last line, divide the equations for $`Z/\tau`$ by the vertex weights $`n_i`$ and use unknowns $`Z_i/(\tau n_i)`$. The off-diagonal of H through a level i is asymptotic to $`c\tau/(\nu h_i^{\nu-1})`$ by (5); after weighting, only movement inward survives, with nonzero limiting factors since $`\tau\beta_{i-1}=\beta_i^\nu`$. The star at fixed v gives a vanishing off-diagonal between equal weights. The direct inner gradient on an edge of level i is $`O(\beta_i^{q-\nu})=o(\beta_i)`$; the star gradient is negligible as well. Thus on each side the limiting triangular system propagates only the exterior entry. Their opposite signs add in $`r^{\mathsf T}Z`$, giving the product.

For a high Q on the $`v=O(\tau)`$ branch this yields

```math
 L_{Q_\tau}=
 \begin{cases}
       \tau A_Q+o(\tau),& A_Q\ne0,\\
       r^{\mathsf T}Z(Q)+o(\tau\beta_m),& A_Q=0 .
 \end{cases}                                                       \tag{23}
```

Indeed $`A_Q=0`$ implies w-order at least three for $`Q_1`$, or its absence. Its contribution through the actions is then $`O(\tau^2(1+\beta_m^{3-\nu}))=o(\tau\beta_m)`$; the higher corrections cost $`O(\tau^3\beta_m^{1-\nu})`$. The direct terms follow from $`v=O(\tau)`$. When $`A_Q\ne0`$, $`O(\tau^2\beta_m^{1-\nu})=o(\tau)`$ suffices for the gradient correction.

### 7. A nonzero limiting star root

Here we compare the odd parts **directly** rather than using a rectangle on the selected root. After matching b, suppose the first odd difference is $`\tau^j P_\tau`$, absorbing the factor two in P here. In this section j is its order; let $`k'`$ be the order of the half-sum, possibly infinite. By (20) the even difference starts at order at least $`j+1`$. If the odd difference is absent, equality follows from (14). We show that a first difference is impossible.

First, the constrained difference at zero is $`O(\tau^{j+1})`$. Indeed $`k'\ge2`$ permits the crude bound on (16); at $`k'=1`$ the other leading odd direction is a multiple of $`w^{\nu+2}`$, so the mixed expression is bounded even against a low P. Its direct product on positive levels is $`O(\beta^{p+1})`$, and the gradient part is $`O(\tau\beta_m^{1-\nu})`$. All $`O(\tau)`$ corrections cost $`o(1)`$.

If $`p>\nu`$, the constrained difference is in fact $`O(\tau^{j+2})`$. For $`k'\ge2`$ the mixed expression against high P is bounded by the same reasoning. For $`k'=1`$ use (20). The two high leading directions have bounded gradients. On positive levels the direct mixed term and R have order $`O(\beta^{p+q-\nu-1})=O(\tau)`$, since $`p,q\ge\nu+2,\ \beta\le\tau^{1/\nu}`$; on the star R vanishes at zero and the direct term is absent. An $`O(\tau)`$ correction against a high power costs $`O(\tau)`$, and two corrections cost $`O(\tau^2\beta_m^{1-\nu})`$. On the regular edges (20) cancels the limiting terms with an $`O(\tau)`$ remainder. This proves the stronger estimate.

For the difference of the **excesses** $`\mathcal J(v)-\mathcal J(0)`$, integrate the explicit graph derivatives at the selected stationary v minus those at zero, along the segment joining the generators. The contribution from an even discrepancy is $`O(\tau^{j+1}\alpha^2)`$. Indeed for any bounded analytic even direction the derivative of its cyclic sum in v is its direct derivative $`O(|v|)`$ plus $`O(\tau(1+\beta_m^{2-\nu}))=O(\alpha)`$ by (16); integrate over a segment of length $`O(\alpha)`$.

For the odd difference after division by $`\tau^j`$, integrate $`L_{P_\tau}`$ from 0 to the stationary v, then average along the interpolation. For $`p<\nu`$, the integral is

```math
                          p_0(2x)(\alpha b)^p+o(\alpha^p).
```

The direct error from later polynomials is $`O(\tau\alpha)`$, and the propagated term is $`O(\tau\alpha\beta_m^{p-\nu})=o(\alpha^p)`$ by $`\alpha=o(\beta_m)`$. This leads the entire comparison, since $`\alpha^p\gg\tau`$ with ratio tending to infinity, a contradiction.

For $`p>\nu`$, use the notation of (22)–(23) with P in place of Q. If $`A_P\ne0`$, the integral is asymptotic to $`\tau\alpha b A_P`$. If $`A_P=0`$, it is asymptotic to $`\alpha b`$ times the product expression for $`r^{\mathsf T} Z(P)`$ in (22), of magnitude comparable to $`\tau\alpha\beta_m`$. In fact the propagated estimates are uniform for $`v=O(\alpha)`$; the direct integral of P costs $`O(\alpha^{\nu+2})=o(\tau\alpha\beta_m)`$, and if $`A_P=0`$ that of $`\tau P_1`$ costs $`O(\tau\alpha^3)`$. The remaining direct errors are $`O(\tau^2\alpha)`$. The leading expression is independent of the interpolation. In either case the result dominates the even excess and the improved constrained bound since

```math
                           \alpha=o(\beta_m),\qquad
                           \tau=o(\alpha\beta_m).
```

The second assertion uses $`\nu\ge3`$ and $`\zeta_m<1/(\nu-1)`$. This gives the contradiction for a nonzero limiting root.

### 8. A zero limiting root

Now $`v=O(\tau)`$, $`\mathcal J_{vv}\sim\tau K`$, and this branch is preserved by reversal with $`v\mapsto-v`$. Use (19)–(20) again with the half-sum, half-difference and $`p\le q`$. Divide the difference of stationary $`\mathcal J`$'s by $`\tau^{j+k'}`$. By the rectangle identity it is

```math
 0=\operatorname{av}_{\rm seg}\sum_i(R+O(\tau))
     +2\operatorname{av}_{\rm sq}
       \left[\mathcal M(P_\tau,Q_\tau)
                    -\frac{L_{P_\tau}L_{Q_\tau}}{\mathcal J_{vv}}\right].
                                                                    \tag{24}
```

The averages are as in [N, (20)]. The leading R cancels the direct mixed contribution on each nonstar edge in the limit by (20); at positive levels the same statement follows by $`D_{\tau,ww}\sim-\nu w^{\nu-1}`$. The nonstar gradient part tends to zero, since for two low exponents $`p+q\ge\nu+1`$ gives $`O(\tau\beta_m^{1-\nu})`$, and against a high exponent the same bound holds. All direct and propagated $`O(\tau)`$ corrections in $`\mathcal M`$ are $`o(1)`$.

If $`p+q=\nu+1`$ both are low and exceed one. The last term of (24) tends to zero by (21) and $`\tau\beta_m^{1-\nu}\to0`$. But $`R(2x,0)=-C(2x,0)\ne0`$ remains on the star. Thus

```math
                            p+q>\nu+1.                              \tag{25}
```

R has w-order at least two. If $`p=1`$ then $`q>\nu`$ and (21), (23), (24) at order one require $`A_Q=0`$.

**Common estimates.** For the smaller scales below we detail the adjustments to [N, §§6–8]. Between any of the interpolated evaluations in (24) the changes satisfy

```math
 \delta X=O(\tau^2),\qquad
       \delta w/w=O(\tau\beta+\tau^2\beta^{-\nu})
                                     \quad\text{off the star}.      \tag{26}
```

At fixed v this is [N, (23)] since $`A_1`$ is common, and moving v by $`O(\tau)`$ costs another $`O(\tau^2)`$ in X by (7), (16). The change on an edge of level i in moving R to the square is bounded by

```math
             O(\beta^{p+q-\nu-1}(\tau\beta+\tau^2\beta^{-\nu})),
                     \qquad \beta=\beta_i .
```

On the square combine R with the first term of twice (16) for P,Q. As in [N, (25)], on each nonstar edge one gets

```math
 \frac{2P_wQ_w}{\nu^2 w^{2\nu-2}}
       \{\tau(2A_1\Gamma+O(\beta^\nu))+O(\tau^2)\}
                                  (1+O(\tau\beta^{1-\nu})).          \tag{27}
```

The order is $`O(\tau\beta^{p+q-2\nu})`$; the preceding R error is smaller on every positive level. On the star the leading R costs $`O(\tau^2)`$ by (25). The next even coefficient costs $`O(\tau)`$ everywhere. For a correction of order $`\tau`$ against a low power q the bound on $`\mathcal M`$ is $`O(\tau\beta_m^{q-\nu})`$ by (16), with an extra factor $`O(\tau\beta_m^{1-\nu})`$ for the gradient part. Against a high power it is $`O(\tau)`$. Two corrections cost $`o(\tau)`$. These bounds concern the constrained terms only; we include the last term of (24) separately.

**Two low powers.** Let $`p,q<\nu`$. Divide by $`4 b_p b_q\tau h_m^{p+q-2\nu}`$. Only the innermost pair matters in (27), giving $`4A_1 x`$. The gradient contribution gives $`2c/D`$, because both pairs of endpoints are disjoint, so there are four products of like signs. All corrections are negligible by the common estimates, since the new scale is larger than $`\tau`$ by an unbounded factor. Both p and q exceed one, so (21) supplies a further $`-2c^2/(D^2K)`$. We obtain

```math
                    0=K-2c^2/(D^2 K).
```

This is impossible as an identity in $`D^{-1}`$, since $`K=4A_1x+2c/D`$.

**One low power.** Let $`p<\nu<q`$. Put $`U=1+c/(DK)`$, not identically zero. The two possible leading terms before the last term of (24) are

```math
              4b_p\tau h_1^{p-\nu}\,cB_Q/D,\qquad
              4b_p\tau h_m^{p-\nu}\,A_Q .                           \tag{28}
```

For the first, multiply the low gradient by (22). The level-i cost is $`O(\tau\beta_{i-1}\beta_i^{p-\nu})=O(\beta_i^p)`$; only the outer endpoints on level one contribute. The second expression is the direct product against $`\tau Q_1`$ on the innermost pair. If nonzero the rest from this correction is $`o(\tau\beta_m^{p-\nu})`$. If zero, the w-order of $`Q_1`$ is at least three, or it is absent, so its entire contribution is $`O(\tau+\tau\beta_m^{p+2-\nu})`$, as for (27). These errors are then smaller than the first scale since $`\beta_m^{p+2-\nu}=o(\beta_1^{p-\nu})`$. The estimates for the other terms are the common ones above, exactly as in [N, (27)–(28)].

When $`p>1`$ and $`A_Q\ne0`$, (21)–(23) multiply the second coefficient in (28) by U to leading order at that scale. When $`p>1`$ and $`A_Q=0`$, the extra term is $`O(\tau\beta_m^{p-\nu+1})=o(\tau\beta_1^{p-\nu})`$, using $`\zeta_m<1/(\nu-1)`$. When $`p=1`$, we already know $`A_Q=0`$; the extra term is $`O(\beta_m)`$, negligible compared with $`\tau\beta_1^{1-\nu}=\beta_1`$ if $`m>1`$. At $`m=1`$, (22) gives

```math
      r^{\mathsf T} Z(Q)\sim -2c^2\tau^2 B_Q/(\nu D^2 h_1^{\nu-1}),
```

so (21), (23) multiply the first coefficient of (28) by U, using $`p_0(2x)=\nu b_p`$.

Thus at $`m>1`$ the second term leads if present and otherwise the first leads, a contradiction. At $`m=1`$ the only possible nontrivial tie would require $`U A_Q+cB_Q/D=0`$; as $`D^{-1}`$ formally tends to infinity U stays bounded, whereas $`B_Q`$ is independent of D and nonzero on an open set. This too is impossible.

### 9. Two high powers and the conclusion

For $`p,q>\nu`$, divide (24) by $`\tau`$. The constrained gradient term tends to $`4c B_P B_Q/D`$ by (22) and the limiting two exterior gradients. The last term of (24) gives $`-2A_P A_Q/K`$ by (23). Every other surviving term is independent of $`D^{-1}`$ at fixed x,y. Indeed (27) and the R movement error are $`o(\tau)`$ on positive levels, as are single corrections there against high powers in the direct product. The next even coefficient merely evaluates at the limiting arguments. On regular edges use (26) to take the same actions to first order; the zero-order terms cancel identically by (20) before first-order movement of the actions. At fixed actions the order-one correction in w comes from (5) alone, independent of D. This is the calculation of [N, §8] with the star omitted from the direct product.

We have therefore obtained an identity in $`D^{-1}`$ with a nonzero linear term, a constant, and a multiple of $`1/(4A_1x+2c/D)`$. This is impossible, and all skew discrepancies have been excluded up to a common reversal.

All normalizations can be performed through any finite weight. Indeed the worst loss in the mixed formula (17) on the branches used here is $`O(1/\tau)`$, so normalizing sufficiently far makes all omitted terms irrelevant to any specified test. Thus the formal graphs agree in a common gauge after at most one reversal; for the square comparison this means one of the half-sum and half-difference vanishes to all orders. The gauge converges by [N, end of §8]: along a regular scaled ray $`I=-u^\nu,\ J=-d_0 u^\nu`$ with $`d_0>0,\ d_0\ne1`$, the first log coordinates are analytic in u, and their difference, up to sign, has the formal series of the gauge evaluated at $`-u^\nu`$. The equality is then analytic in the nonsingular graph coordinates. As in [S, §8], the common normal chart transported along the phases and the finite excursion gives the required conjugacy. This proves Theorem 1. $`\square`$

The use of two independent displacements does not amount to observing other polygons. It follows from the exact series on (1) and the logarithm in (9). At a constant original exponent that step is unavailable. Also, for two excursions there are not two distinct repeated positions: (11) then gives no difference variable and (14) alone need not see a skew part.
