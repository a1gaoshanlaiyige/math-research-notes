# A diagonal in the double Farey spectrum of a convex billiard
## One slow sample, or two samples at arbitrary depths

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　原来的两层测量在每个保留的标号旁都要再取一个无穷序列。这里每处只量一次，例如内层深度取外层下标的对数上取整。外层仍准许任意稀的无穷子列。也可以每处量两次，此时连内层深度的增长方式都不限。结论是恢复整张两层标长表的尾部。尤其在通常的非线性鞍点处，这已能还原周期轨和接轨附近的解析辛动力学，允许反时。
>
> 最大周长可能在好几条路径中择优。先把一对长短相间的等待合成一个弱耦合的作用函数，再为它构造随耦合消失仍有固定半径的正规坐标。只剩一个接缝可能分叉。最后以面积为变量，两张候选表第一次不同的系数对内层深度至多是一次式。因此不用猜哪一张表胜出，也不需要假设相切的接缝会横截地打开。

### 1. The data

Consider a bounded strictly convex billiard in the plane with regular real analytic boundary. Use a positive period-one boundary parameter. Let $`L_{P,Q}`$ be the maximum perimeter of Q steps of winding P, with lifted increments in $`[0,1]`$. Use the convex continuous extension of $`\beta(P/Q)=-L_{P,Q}/Q`$. Fix a reduced $`v=p/q\in(0,1)`$. Assume:

* The maximizing periodic orbit is unique up to cycling and hyperbolic.
* The increasing minimizing connection is unique up to lift and time. More precisely, indexing the lifted periodic sites in increasing order by $`a_i`$, $`a_{i+q}=a_i+1`$, use the minimum of excess negative chord length, subtracting $`q\beta(v)`$ per block, between the two phases

```math
 z_{iq+j}-ip\longrightarrow a_{jp}\quad (i\to-\infty),\qquad
 z_{iq+j}-ip\longrightarrow a_{1+jp}\quad (i\to+\infty),
 \qquad 0\le j<q .
```

In this representative the shift by q steps with lift correction is immaterial. The other gaps are equivalent.

Put $`0<b<q,\ pb\equiv-1\bmod q,\ h=(pb+1)/q`$, and

```math
 \begin{aligned}
 (U,V)&=(pn+h,qn+b),\\
 (P,Q)&=(2U+p,2V+q),\\
 (\mathcal P,\mathcal Q)&=m(P,Q)+(U,V),\qquad
             \mathcal L(n,m)=L_{\mathcal P,\mathcal Q}.
 \end{aligned}                                                       \tag{1}
```

Throughout, n and m are positive integers. These are primitive markings since $`QU-PV=1`$. In particular $`q\mathcal P-p\mathcal Q=2m+1`$.

**Theorem 1.** Compare two such tables. On an unbounded set of n suppose

```math
          \mathcal L(n,m)-\widetilde{\mathcal L}(n,m)
                        =O_C(e^{-C\mathcal Q})\quad(C>0)             \tag{2}
```

at the samples specified by **any one** of the following rules.

1. One m per n, with $`m\to\infty,\ \log m=o(n)`$, and $`\log m/\log n`$ tending to zero, to a positive irrational number or to infinity.
2. One m per n with $`m\to\infty,\ \log m=o(n)`$, when **both** q-returns have constant exponent in analytic hyperbolic normal form.
3. Two distinct m per n, the smaller tending to infinity. No other growth condition.

Then

```math
             \mathcal L(n,m)=\widetilde{\mathcal L}(n,m)
                  \qquad(n\ge n_0,\ m\ge m_0) .                     \tag{3}
```

In particular exact samples suffice. Neither transversality nor a nonlinearity hypothesis is needed in rule 1 or rule 3. The first rule includes $`m=\lceil\log n\rceil,\ \lceil n^{\sqrt2}\rceil`$ and $`\lceil e^{\sqrt n}\rceil`$. The two depths in rule 3 may be consecutive.

**Corollary 2.** Under these hypotheses the analytic symplectic dynamical germs along the periodic and connecting orbits agree up to overall reversal in each of the following cases:

* at least one original return exponent is nonconstant;
* the connection is transverse;
* the connection is tangent with equal slopes, as defined below.

In the last two bullets the class can be tested on just one table. Germ agreement means an analytic diffeomorphism of neighborhoods carrying one marked compact set to the other and conjugating the collision maps symplectically, or conjugating one to the inverse of the other anti-symplectically. There is no general assertion of table congruence.

**Inputs.** We use [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md), §2 on localization, the graph and the action telescope, with its inputs. See also [N, *One sparse sequence at a nonlinear billiard saddle*](one-sparse-sequence-at-a-nonlinear-billiard-saddle.md), §§2–3, for the scaled edges. The threshold argument and mode method are from the companion *The one short wait inside a double Farey test* [O], §§2,4. We include the uniform arguments used here. Corollary 2 uses the companion inverse theorems *One trace splits the two excursions of a marked billiard polygon*, *A transverse connection from the two-excursion list alone*, and *The outer sheets of a double Farey test*, respectively. None of the inverse theorems is used to prove Theorem 1. We make no priority assertion.

### 2. A repeated pair and one closing edge

Use a fixed sufficiently large common R and the cut $`(-Rq,Rq+b)`$ on the chosen connection. The local q-return and the waiting primitive are

```math
 (X_0,Y_0)\longmapsto (X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\quad
 I=X_0Y_0,\quad \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\quad
 \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

Write $`k=n-2R,\ t=\mu^k`$.

**Word and localization.** Uniformly in m as n tends to infinity, maximizing polygons at (1) use m pairs of waits $`k,k+1`$ and a final k, each wait followed by one excursion. Indeed put $`d=2m+1,\ A=dn+m`$; then $`(\mathcal P,\mathcal Q)=(pA+dh,qA+db)`$. For a lifted maximizing polygon $`u_i`$, the first i such that

```math
                      u_{iq+jb}-ip-jh
```

reaches a fixed threshold strictly between $`z_{-q}+p`$ and $`z_0`$ defines $`M_j`$. Translate ordering gives strict increase in i and

```math
 \lfloor rA/d\rfloor\le M_{j+r}-M_j\le\lceil rA/d\rceil,\qquad
 M_{j+d}=M_j+A .
```

In fact the comparison shift with time $`iq+rb`$ and lift $`ip+rh`$ has numerator $`id-rA`$. Thus the differences are n and $`n+1`$, the longer isolated, with m longer and $`m+1`$ shorter. Remove $`2R`$ for each cut. The cyclic word is as claimed; reversal only changes its origin.

For clarity on uniformity, center at **any** of these crossings. As in [O, §2], every finite-window limit minimizes on fixed finite segments by continuity of pinned costs, and has interior steps. The block positions with p removed are monotone, with total limiting advance at most one by ordering over each fixed number of blocks. Their limiting tails are periodic minimizers: translates on the tails are periodic by convergence in every phase, and a strictly better periodic cost would improve long segments by splicing with bounded end pieces. If the limits in phase zero are $`a_i,a_l`$, comparison with the shift $`Nq+b`$ and lift $`Np+h`$ for fixed N, first sending N to infinity in the limit path and then the initial index to minus infinity, gives $`a_{l-1}\le a_i`$. The threshold therefore forces the stated two phases. Finite-segment minimality gives minimization of the connecting cost by comparison with paths joined to the limiting phases, using the nonnegative telescoping normalization in the localization input of [S]. The joining blocks have vanishing corrected cost as their ends tend to the phases. Uniqueness and the strict threshold fix the translate. This proves uniform convergence at the crossings by subsequences. Between cuts the block positions stay between the end positions, so pinned uniqueness near the periodic sites puts every wait in the chart for R sufficiently large.

**Local action.** The finite excursion takes $`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$, with $`dS=r\,dI+s\,dJ`$. Normalize $`S=I=J=0,\ r=s=r_*`$ at the connecting point, and put

```math
       x=-e^{2r_*},\qquad y=\mu x,\qquad
       \widehat S=S-r_*(I+J),\qquad s_t(X,Y)=\widehat S(tX,tY)/t .
```

Use $`a_0=x,\ a_1=y`$ for the two scaled wait values (distinct from the indexing of the periodic sites). Define

```math
 f_i(X)=X(\log(X/a_i)-1)+(k+i)\Omega(tX)/t,\qquad i=0,1.
```

With $`X_j`$ the short-wait variables and $`Y_j`$ the long, the telescoped excess cost is

```math
 \begin{split}
 D(n,m)&=-\mathcal L(n,m)-\mathcal Q\beta(v)-d\beta'_+(v)/q\\
 &=t\,\operatorname{stat}\left\{
 \sum_{j=0}^{m-1}\big[f_0(X_j)+f_1(Y_j)
             -s_t(X_j,Y_j)-s_t(Y_j,X_{j+1})\big]
                  + f_0(X_m)-s_t(X_m,X_0)\right\}.                 \tag{4}
 \end{split}
```

Here $`\operatorname{stat}`$ means the stationary value at a measured extremum. At a singular projection use an edge auxiliary variable as below. This is [S, (5)] with the above word. In particular an equation at a wait i reads

```math
            f_i'(X)=s_{\rm previous}-r_*+r_{\rm next}-r_* ,
```

using the two adjacent endpoint logs. Every maximizing polygon has scaled actions $`X_j\to x,\ Y_j\to y`$ uniformly: the logs converge at the cuts, and the actual small actions first decay exponentially by the hyperbolic return, so k times their size tends to zero. Conversely all real small solutions in these cut neighborhoods yield admissible polygons. The equations match the waiting orbits to true excursion arcs, keeping the endpoint signs and the prescribed lifts; the waiting charts use stable entry and unstable exit of small fixed sizes. Thus one takes the **least** excess among the local solutions, not necessarily every stationary value.

For a transverse connection S is analytic in the two actions, with $`S_{12}(0,0)\ne0`$. Put $`\nu=1`$ in this case. Otherwise, as in [S, (4)], $`K=S-Js`$ is analytic in $`I,s`$, and

```math
 \begin{aligned}
 r=K_I&=r_*-M(s-r_*)+O(I,(s-r_*)^2),\\
 J=-K_s&=MI+c^{-\nu}(s-r_*)^\nu
                   +O(I^2,I(s-r_*),(s-r_*)^{\nu+1}),
 \quad M,c>0,\quad \nu\ge3\ \text{odd}.
 \end{aligned}                                                       \tag{5}
```

Use reversal to take $`M\le1`$; equal slopes means $`M=1`$. Write $`\tau=t^{1/\nu}`$ and, at tangency, $`s-r_*=c\tau W,\ r-r_*=c\tau U`$. On an edge $`X\to Y`$ use $`K+Js`$ in place of S and vary W. Then

```math
    Y=MX+W^\nu+O(\tau W^{\nu+1},\tau XW,tX^2),\qquad
    U=-MW+O(\tau W^2,\tau^{\nu-1}X).                                \tag{6}
```

The auxiliary $`s_t`$ is analytic through zero scale with W bounded; its derivative in W is $`c\tau`$ times the residual in the first equation. All W are bounded by (5), and tend to the real odd roots of the limiting differences.

It follows that $`D/t\sim-[(m+1)x+my]`$ uniformly. From (2) we obtain in order the same $`\beta(v),\beta'_+(v)`$ by the limit and difference quotient, then the same $`\ell,x`$ by the exponential rate and leading coefficient of $`D/(2m+1)`$. The remaining error in $`D/t`$, per pair, is $`O((1+k)t)`$ in the transverse case. At tangency it is asymptotic, as both indices diverge, to

```math
             -\frac{c\nu\tau}{1+\nu}
             \left(|y-Mx|^{1+1/\nu}+|x-My|^{1+1/\nu}\right) ,
```

by (6) or [N, (5)]. In this expansion the leading linear displacement at each wait cancels by stationarity of the limiting $`f_i`$, and the one closing edge contributes only $`O(\tau/m)`$ per pair. Hence the case and $`\nu`$ agree.

### 3. One scalar chain

We reduce one pair to a single nearest-neighbor cost. The small parameters in each row below are u and z, regarded as independent near zero; the values in the table are physical. Use $`d_0`$ for the thickness of the weak coupling as an exponent of u.

```math
\begin{array}{c|cccc}
 &u&z&d_0&\text{overall scale }s_0\\\hline
 \text{transverse}&t&kt&2&t\\
 \text{tangent},\ M\ne\mu&\tau&kt&2&t\\
 \text{tangent},\ M=\mu&\tau^{1/\nu}&kt/\tau&\nu+1&t\tau^2
\end{array}                                                         \tag{7}
```

The nonlinear waiting term is analytic in u,z since $`\Omega(I)=O(I^2)`$. It is independent of z for constant exponent. Put $`\delta=u^{d_0}`$.

**Lemma 3.** In the variables below, the cost (4) has the form

```math
      D=m d_L+d_B+s_0
       \left\{\sum_{i=0}^{m-1}L(P_i,P_{i+1})+B(P_m,P_0,w)\right\}   \tag{8}
```

at stationarity. All functions are analytic through $`u=z=0`$, including the constants $`d_L,d_B`$. The variable w occurs only for equal slopes. In that case impose $`B_w/u=0`$ by analytic division, with limiting equation a nonzero constant times $`w^\nu=0`$ once the endpoints have been set to their common limiting value.

There is an analytic uniform state $`P_c`$ satisfying $`L_1(P_c,P_c)+L_2(P_c,P_c)=0`$, and

```math
 L_{12}(P,P')=\delta H(P,P'),\qquad H>0,\qquad
                 L_{11}(P_c,P_c)+L_{22}(P_c,P_c)<0.                \tag{9}
```

The inequalities hold through zero scale. At the origin in the parameters all interior states tend uniformly to the central state. The two end states also do so except in the last row of (7); there they have finite shifted limits. All end equations have nonzero diagonal pivots at zero scale, with w held fixed. The mixed estimate (9) holds also on the real segments between the limiting end states and the center, on the sides used by the chain.

**Proof.** In the first two rows use $`P_j=X_j`$, eliminate the long variable Y of each pair, and take $`L,B`$ directly as the pair and closing terms in braces in (4), with $`d_L=d_B=0`$. Both ordinary edge projections are regular: for (6) use the nonzero roots on the two orientations. Keep $`w=W`$ on the closing edge only if $`M=1`$, in which case the limiting divided equation is as claimed. The Y pivot at zero is $`1/y`$, the short pivot $`1/x`$. At $`u=0`$ the pair cost is separable. After Y elimination the mixed derivative is

```math
 -\frac{(s_t)_{12}(X,Y)(s_t)_{12}(Y,X')}
 { f_1''(Y)-(s_t)_{22}(X,Y)-(s_t)_{11}(Y,X')} .                    \tag{10}
```

In the transverse case each numerator factor divided by t tends to $`S_{12}(0,0)`$. At regular tangent projections division by $`\tau`$ gives the respective $`-cM/(\nu W^{\nu-1})`$ by (6). This proves (9).

In the last row of (7), put $`X=x+\tau P,\ Y=y+\tau Q'`$ (here $`Q'`$ is a scaled variable, not a period). Call the three edges $`X\to Y,\ Y\to X',\ X_m\to X_0`$ respectively A, B-edge and C. The latter two have limiting roots

```math
             w_B=(x-My)^{1/\nu},\qquad w_C=((1-M)x)^{1/\nu},
                  \qquad w_B<w_C<0.
```

The wait equations give bounded P and $`Q'`$. The A root tends to zero. Thus at the physical limit

```math
 \begin{aligned}
 Q'&\to-cyM w_B<0,\qquad P_c\to cxw_B>0,\\
 P_0&\to cxw_C>0,\qquad P_m\to cx(w_B-M w_C)>0 .                  \tag{11}
 \end{aligned}
```

Indeed the right sides of the short-wait equations divided by $`\tau`$ are c times the preceding root minus cM times the following root, and the long equation uses a preceding A and following B-edge. In particular the A root can be put equal to $`u v_A`$; divide (6) by $`\tau`$ after canceling $`y=Mx`$. This gives

```math
                v_A^\nu= Q'-MP+O(u).
```

The leading right side is strictly negative, also on all interpolating segments in (11). This is a simple analytic branch. The division of the long wait equation by $`\tau`$ leaves the pivot $`1/y`$; for the short equations it leaves $`1/x`$. The arguments first give uniform convergence for all measured solutions and then analytic elimination in neighborhoods of those limits.

Divide the pair and closing costs in braces in (4) by $`\tau^2`$ after removing their variable-independent terms through scales below $`\tau^2`$, transferring the latter with factor t into $`d_L,d_B`$. Indeed their P and $`Q'`$ derivatives, after using the projected roots, have factors $`\tau^2`$ by the log equations, also for independent z. This proves analyticity; at $`u=0`$ the scaled state dependence has separable quadratic costs with the indicated pivots. The mixed derivative is unchanged from (10), since the two state scalings cancel the cost scaling. The A factor divided by u now has limit $`-cM/(\nu v_A^{\nu-1})`$, the B-edge factor is still of order $`\tau`$; the denominator tends to $`1/y`$. This proves (9) in the last case. In all cases we use the implicit function theorem for $`P_c`$. $`\square`$

We record the nonvanishing of the displacements caused by the closing edge. In the first two rows of (7) the two gradient differences

```math
                  B_i(P_c,P_c,w)-L_i(P_c,P_c),\qquad i=1,2          \tag{12}
```

are u times units at the origin of all parameters, including w if present. For $`i=1`$ the ordinary outgoing A is replaced by C; for $`i=2`$ the incoming B-edge is replaced by C. Thus at transversality the two leading coefficients both equal $`S_{12}(0,0)(y-x)`$; at tangency they are $`-cM(w_A-w_C)`$ and $`c(w_B-w_C)`$, with $`w_A=(y-Mx)^{1/\nu}`$ and the analogous B-edge and C roots. All are nonzero. In the last row of (7) both end shifts in (11) from the limiting center are nonzero.

### 4. A chart uniform at zero coupling

We give details because an ordinary fixed-parameter convergence theorem for hyperbolic normal form need not supply the uniformity in this problem. At positive u the transfer takes $`(P,P')`$ to $`(P',P'')`$ by

```math
                       L_2(P,P')+L_1(P',P'')=0 .
```

It preserves the differential of $`\alpha=-L_1(P,P')\,dP`$, and the change of that primitive is $`dL`$.

**Lemma 4.** In a fixed neighborhood of the central pair there are analytic coordinates $`\xi,\eta`$, depending analytically on u,z through zero, in which transfer is

```math
             (\xi,\eta)\mapsto(\lambda(Z)\xi,\eta/\lambda(Z)),
             \qquad Z=\xi\eta,\qquad \lambda=\delta\Lambda,\quad
                           \Lambda(0)>0 .                           \tag{13}
```

Here and below unit inequalities for $`\Lambda`$ hold also at zero parameters. The chart $`P=X(\xi,\eta),P'=Y(\xi,\eta)`$ has $`[X]_1=\xi`$, where brackets indicate the mode (first degree minus second degree). In these coordinates

```math
                  \alpha=\kappa\eta\,d\xi+dR,\qquad
             \kappa=-\delta H(P_c,P_c).                             \tag{14}
```

The transfer identity applies for both arguments in a small fixed chart, whenever the incoming stable and outgoing unstable coordinates are sufficiently small and matched by (13).

**Proof.** First center, shrink both variables by the same small constant, and divide the cost by the square of that constant. Subtract the constant and the linear telescoping part before division. At shrink parameter zero the cost is quadratic; (9) still holds. Work at unit radius in these scaled variables. We use the mode method of [O, §4]. In the absolutely summable series algebra with weights $`1+|i-j|`$ for $`\xi^i\eta^j`$, take as unknowns

```math
  [X]_0=[Y]_0,\quad [X]_{\ge2},\quad [Y]_{<0},\quad \Lambda(Z).
```

Require $`[X]_1=\xi`$ and, for $`j>0`$,

```math
       [Y]_j=\lambda^j[X]_j,\qquad [X]_{-j}=\lambda^j[Y]_{-j}.
```

With $`D_*=\xi\partial_\xi-\eta\partial_\eta`$, $`B_0(X,Y)=\int_0^Y H(X,s)\,ds`$ in centered, scaled variables, solve

```math
 \begin{aligned}
 [L_2]_j+\lambda^j[L_1]_j&=0 &&(j\ge0),\\
 [L_1]_{-j}+\lambda^j[L_2]_{-j}&=0 &&(j\ge2),\\
 [B_0(X,Y)D_* X]_0&=H(0,0)Z .
 \end{aligned}                                                       \tag{15}
```

All derivatives of L here are evaluated at $`X,Y`$. Divide the first two lines for nonzero modes by $`\delta`$. The equations are analytic: separate out the pure one-variable terms of L, leaving a mixed part divisible by $`\delta`$; positive modes of a function of Y alone vanish at least to order $`\delta`$, and similarly negative modes for X. The summed mode multipliers are bounded for $`\|\lambda\|<1`$, and $`[fD_*g]_0`$ is a bounded bilinear operation. The final equation takes values in the zero modes with zero constant term.

At zero shrink and zero parameters the unscaled Hessian diagonals have sum $`D<0`$; write $`H_0=H(0,0)>0`$. The equations in succession set the common zero mode to zero by D, the modes $`j\ge2`$ of X and $`-j\le-2`$ of Y to zero by $`H_0`$, the first positive equation to $`\xi(H_0+D\Lambda)=0`$, and the area equation to $`H_0\xi[Y]_{-1}=H_0Z`$. These pivots give a boundedly invertible derivative (shifts on the indicated mode spaces are bounded). This proves analytic solvability by the implicit function theorem. Undo the scaling, rescaling both normal coordinates in the same way. The chart fixes the center by the constant equations there. Its derivative is invertible on a uniform neighborhood.

There is no missing first negative equation. For positive u, the full transfer residual as a germ is $`L_2(X,Y)+L_1(X,Y)\circ\mathcal N`$, with $`\mathcal N`$ as in (13). Only mode $`-1`$ could remain. Its product with $`D_*Y`$ has zero constant mode by
$`[D_*L(X,Y)]_0=0`$, since $`X\circ\mathcal N=Y`$ and composition preserves mode zero and commutes with $`D_*`$. But $`[D_*Y]_1=\lambda\xi`$, so the residual vanishes. The area density $`H(X,Y)\det D(X,Y)`$ is now invariant under $`\mathcal N`$, hence is a function of Z. Its zero mode is the Z-derivative of the last left side of (15), by the monomial identity $`iq-jp=n(i-j)`$ when $`i+p=j+q=n`$. This gives (14) by integration, with R analytic in the parameters. Finally write $`\xi_0,\eta_1`$ for the stable input and unstable output, solve $`Z=\lambda(Z)\xi_0\eta_1`$, and put $`\eta_0=\lambda\eta_1,\ \xi_1=\lambda\xi_0`$. All identities extend in these bounded arguments. Conversely, sufficiently small consecutive pairs solving the stationary equation have this form: with the first and last physical entries fixed, the middle one is determined by the nonzero sum of diagonal pivots. In the matched chart these first and last entries give local coordinates by their invertible derivative at zero coupling. $`\square`$

### 5. The seam and its action

Take $`a=m-3>0`$ transfers from $`(P_1,P_2)`$ to $`(P_{m-2},P_{m-1})`$. All intervening pairs are in the small chart of Lemma 4 for n large by Lemma 3. The one-step normal identity gives the following two ends, where initially r is an independent small positive parameter:

```math
                  (\xi,r\eta),\qquad (r\xi,\eta),\qquad
                Z=r\xi\eta,\qquad r=\lambda(Z)^a .                 \tag{16}
```

Indeed Z is preserved at each step. Conversely the matched ends give the whole segment by (13), since the stable and unstable coordinates are largest at the respective ends.

Keep the four stationarity equations at sites $`0,1,m-1,m`$, using these endpoint pairs. With r independent they determine $`P_0,\xi,\eta,P_m`$ analytically in $`u,z,r,w`$, with w absent unless $`M=1`$. At $`u=z=r=w=0`$ the two outside states have the limits of Lemma 3, and the chart arguments vanish. The pivots are the uncoupled short-state diagonals and the two nonzero axis derivatives of the chart. This proves the assertion on fixed neighborhoods independent of a. If w is present one equation $`F(w,u,z,r)=0`$ remains, with $`F(w,0,0,0)`$ a nonzero multiple of $`w^\nu`$. In fact at $`u=0`$ the end-state equations at zero z,r do not see w. Thus there are finitely many small w branches by Weierstrass preparation.

At $`r=0`$, with $`w\to0`$ if present, the two chart arguments satisfy

```math
                 \xi=u^{d_0+e}\times\text{unit},\qquad
                 \eta=u^{d_0+e}\times\text{unit},                   \tag{17}
```

where $`e=0`$ in the last row of (7) and $`e=1`$ otherwise. To see this, hold the outside states fixed. The equation at site 1 has residual at $`\xi=0`$

```math
             L_2(P_0,P_c)-L_2(P_c,P_c)
                         =\delta\int_{P_c}^{P_0}H(v,P_c)\,dv .
```

Its $`\xi`$-derivative is a unit. The site $`m-1`$ uses the other such integral with $`P_m`$. In the last row of (7) the shifts are nonzero even at the limit by (11). Otherwise both outside displacements are u times units by (12) and the diagonal pivots: in the outside equations the dependence on the two interior displacements carries another $`\delta`$. This proves (17), including nonzero limiting coefficients independent of the branch. All estimates concern an actual small common domain; no division by a possibly flat tail is used.

We now compute the stationary value with no factor growing like a except for a central term. At a normal step

```math
          L=L_c+\int_0^Z\kappa v\,d\log\lambda(v)
                       +R_{\rm next}-R_{\rm current},\qquad
                  L_c=L(P_c,P_c).
```

Indeed its differential is the change of (14). Define $`J=s_0\kappa Z`$,

```math
 \begin{split}
 D_c&=d_L+s_0 L_c,\qquad
 N(J)=D_c+\int_0^J v\,d\log\lambda\big(v/(s_0\kappa)\big),\\
 G&=3d_L+d_B+s_0\{L(P_0,P_1)+L(P_{m-2},P_{m-1})+
       L(P_{m-1},P_m)+B(P_m,P_0,w)+R_{\rm out}-R_{\rm in}\}.
 \end{split}
```

The expression for G just uses the two ends of (16); it does not depend on a. $`D_c`$ is the ordinary two-wait center cost. N evaluated on J is analytic through zero u in the Z variable (the multiplier's constant small factor cancels). On each branch, varying r alone, we have

```math
                 D=a N(J)+G,\qquad dG=-J\,d\log r .                 \tag{18}
```

The equality of costs uses the physical matching (16), but the differential holds before that matching. In fact the differential of the three remaining L's plus B after end stationarity is $`\alpha_{\rm in}-\alpha_{\rm out}`$. The w term vanishes on a stationary branch. The R terms cancel and the normal contribution is $`s_0\kappa(r\eta\,d\xi-\eta\,d(r\xi))`$.

In particular if $`G_0`$ denotes a branch limit at $`r=0`$, then in the tangent case

```math
         G_0-3D_c
          =t\left[-x-\tau\frac{c\nu}{1+\nu}
                         |(1-M)x|^{1+1/\nu}+o(\tau)\right] .        \tag{19}
```

For this assertion compute the three ordinary pairs in G and the extra closing edge before subtracting constants. At zero r the normal charts have endpoints $`O(u^{d_0+e})`$ by (17). Their R difference contributes $`o(t\tau)`$ since R is uniformly analytic and $`s_0\le t`$. Each ordinary pair has the same expansion to order $`t\tau`$ as the center: its short and long variables differ from $`x,y`$ by $`O(\tau+kt)`$, and (6) gives the same limiting roots. The closing edge gives the displayed correction, also when its limiting root vanishes. This proves (19).

### 6. Uniform separation of the small parameters

Here are details justifying the branch expansions needed when n and m grow together. Write

```math
       u=e^{-\omega k},\quad z=k u^b,\qquad \omega>0,\quad b\ge1
```

in this section only, using b for the integer exponent from (7). Use common subdivisions of the exponents for the two tables; $`\omega`$ is a positive rational multiple of the already common $`\ell`$.

**Preparation.** There is a fixed positive integer J' such that all the small w branches, if needed, are analytic in $`r^{1/J'}`$ at zero along the physical parameters, on disks of radius at least $`e^{-Ck}`$ in that root, for k sufficiently large. The branches can be labeled consistently with a fixed set of real branches for positive r. Their Taylor coefficients, and those of analytic functions of these branches, are meromorphic germs in two variables of the form

```math
              U^{1/J'},\ h_0^{1/J'},\qquad
                       h_0=1/k,\quad U=u h_0^{-A}                   \tag{20}
```

for a fixed sufficiently large integer A. We may enlarge A and take finer subdivisions. A nonzero coefficient, or nonzero difference of such coefficients, has leading equivalent

```math
                    c_1 e^{-\ell\gamma k} k^\rho,\qquad
                 c_1\ne0,\quad \gamma,\rho\in\mathbb Q .            \tag{21}
```

For constant exponent on both sides all the coefficients can be taken meromorphic just in fractional powers of u, with $`\rho=0`$. These statements apply also to logarithms of analytic units taken near a fixed positive constant.

To prove them take the monic preparation polynomial and its square-free part over the fraction field of analytic germs in $`u,z,r`$. Use finitely many nonzero analytic germs to control all denominators and the discriminant of this part, and the identities that it divides the original polynomial and that the latter divides a power of it. For each such germ first factor the initial power of r. In the constant coefficient left over, substitution of $`u=h_0^A U,\ z=h_0^{Ab-1}U^b`$ makes the least U degree a power of $`h_0`$ times a unit: for a given U degree the different z degrees give different powers of $`h_0`$. Choose A large enough that higher U degrees also have at least this power of $`h_0`$, simultaneously for the finite list. Now put $`r=U^{A'}h_0^{A'}v`$ with $`A'`$ sufficiently large. Every germ in the list is a monomial times a unit on a small polydisk.

On its punctured product, the distinct roots form a finite unramified covering; taking a common power cover in the three variables kills their permutation monodromies. Roots are bounded by the original monic polynomial, so extend across all axes by removability. The real positive octant has a constant subset of real branches by distinctness there and conjugation. Our physical parameters have U exponentially small and $`h_0=1/k`$; undoing the v scaling gives the asserted disk and coefficient fields. Expansion first in the fractional U variable and then in $`h_0`$ proves (21) by taking quotients. A further increase of A merely substitutes U times a positive power of $`h_0`$; one may likewise take a common exponential variable for different rational subdivisions. Without z this proof uses just $`r=u^{A'}v`$. This argument does not require separation of coincident roots of the **original** polynomial.

Set $`\lambda_c=\lambda(0)>0`$, and let

```math
              H_*=\lim_{r\downarrow0}J/r=s_0\kappa\,\xi(0)\eta(0)
```

on a chosen branch. By (17), $`H_*`$ is a power of u times a nonzero limiting constant times $`1+o(1)`$, with no power of k in that leading equivalent. In particular it never vanishes for large k. For convenience we write

```math
             j=J/H_*,\qquad r=j e^{D_*(j)},\qquad
             \lambda(Z)=\lambda_c e^{B_*(j)},\quad Z=H_*j/(s_0\kappa).
                                                                    \tag{22}
```

Here $`D_*`$ denotes a scalar function, not the earlier mode operator. The two new series, vanishing at zero, are convergent in $`j^{1/J'}`$. They still have coefficients of the indicated field. In fact $`j=r(1+O(r^{1/J'}))`$ at fixed k, with unit constant term in the ratio, so inversion on the root variable is ordinary.

**Uniform bounds.** All series just used, including inverses in (22), are bounded by $`e^{Ck}`$ on disks of radius $`e^{-Ck}`$ in their root variables, increasing C if necessary. Indeed upon passage to the cover the original roots are uniformly bounded; the only losses before inversion are the monomial scalings and divisions by nonzero coefficients of type (21). Shrinking root disks by an exponential factor makes a normalized analytic unit $`1+o(1)`$ there, by Cauchy estimates, and the inverse with derivative one is then obtained on half the smaller disk by Rouché's theorem. Substitution in the matched equation

```math
       j=v_0\exp A_a(j),\qquad v_0=\lambda_c^a,\qquad
       A_a(j)=a B_*(j)-D_*(j)                                      \tag{23}
```

costs at most a further factor $`(1+a)^{C}`$ in reciprocal radii and bounds. This follows by applying the same argument to $`j^{1/J'}\exp(-A_a(j)/J')`$, shrinking first until $`|A_a|\le 1/10`$. Hence for all large k and a the prescribed small match is unique on each branch. Every physical solution is in these disks: (16) gives $`r\le(C\delta)^a`$ and the analytic endpoint bounds give $`j=O(e^{Ck}r)`$. Conversely positive small r and j correspond on each real branch, yielding actual polygons by §2.

For any fixed truncation degree, Taylor remainders in the root of $`v_0`$ are consequently bounded by the first omitted root power times $`e^{C'k}(1+a)^{C'}`$, with $`C'`$ depending on that degree, for all large k and a. This follows by Cauchy estimates since $`\lambda_c^a\le e^{-c k a}`$ for some $`c>0`$. Coefficient formation is by field operations and power series composition, giving polynomials in a over the coefficient field above.

### 7. Why only one affine comparison is needed at a time

From (18), (22) and (23) the excess of a matched branch is

```math
             aD_c+G_0+
                  H_*\left[-j+\int_0^j s\,dA_a(s)\right],
              \qquad j=v_0 e^{A_a(j)}.                              \tag{24}
```

The bracket begins with $`-v_0`$. Suppose two series $`A_a`$ agree in degrees below $`\sigma>0`$, and let $`\Delta`$ denote the difference of their coefficients at $`j^\sigma`$. Then the difference of the two brackets begins, allowing a zero coefficient, with

```math
                        -\frac{\Delta}{1+\sigma}\,v_0^{1+\sigma}.    \tag{25}
```

Indeed the matched j changes by $`\Delta v_0^{1+\sigma}`$ to this order, and integration adds back the fraction $`\sigma/(1+\sigma)`$. Here $`\sigma`$ ranges over multiples of $`1/J'`$. In particular the first distinguishing coefficient is **affine** in a, not a polynomial of degree growing with the depth of the comparison.

For each table one branching choice gives the least value simultaneously for all sufficiently large k and a. To prove this compare any two of its finitely many real branches. The term $`aD_c`$ agrees. If the $`G_0`$'s differ, the sign stabilizes by (21), and all subsequent terms are smaller uniformly for large k and a. Next compare $`H_*`$, using the common $`v_0`$. If those also agree then $`B_*`$ agrees because it uses just the common ordinary chart and $`H_*`$. Thus the first possible difference in (25) comes from $`D_*`$ alone, with no a dependence. The sign again stabilizes by (21) and the uniform remainder estimates. If there is no first difference, the values agree identically on the common disks. In this last argument equality of the germ coefficients gives equality at the physical parameters simultaneously: the underlying bounded analytic functions on the common power cover have the same Taylor coefficients there, with only denominators from the common normalizations and inverse units. Equivalently the coefficient identities continue on the small positive parameter domain where these denominators are nonzero.

There is at least one real branch by the physical extremum. Conversely each branch supplies an admissible value, so this pairwise ordering proves the assertion. We may henceforth use (24) on a **single** branch of each table, even in cases of nonuniqueness.

### 8. Extracting the whole array

Say a sampled real or complex quantity is negligible at $`(k,a)`$ if its modulus is at most $`e^{-c k a}`$ for some $`c>0`$, eventually on the sample. Any fixed losses $`e^{Ck}(1+a)^C`$ are harmless when $`k,a\to\infty`$. The hypothesis (2) gives negligibility even after division by any fixed positive power of $`\lambda_c^a`$, since $`\mathcal Q`$ is comparable to ka.

We repeatedly use this test for coefficients A and B of type (20):

```math
              a A+B\ \text{negligible on the sample}
                    \quad\Longrightarrow\quad A=B=0 .              \tag{26}
```

Indeed, for rules 1 and 2, if both are nonzero, $`a`$ cannot be asymptotic to the magnitude of $`-B/A`$. By (21) such a magnitude has a fixed positive leading factor times $`e^{-\ell\gamma k} k^\rho`$. The exponential is ruled out unless $`\gamma=0`$, and the remaining power by the growth assumption, including the fact that $`a\to\infty`$. In rule 2 the power is zero. A single nonzero term cannot be negligible either. For rule 3 subtract the expressions at $`a_1<a_2`$; the difference $`a_2-a_1`$ is at least one, so A vanishes by (21), then B does also. These conclusions give equality of coefficient germs, not just equality of leading equivalents. As a variant, rule 1 works under the sole growth requirements $`a\to\infty,\ \log a=o(k)`$ and exclusion of $`a\sim c k^\rho`$ for all positive constants c and positive rational $`\rho`$.

In the difference of (24), all but the first two terms are negligible. By (26), $`D_c`$ and $`G_0`$ agree respectively. In the tangent case (19) now detects equality of slopes. Next the difference of the leading remaining terms gives

```math
                 H_*\lambda_c^a
                  =\widetilde H_*\widetilde\lambda_c^a
                              (1+O(e^{-c k a})) .                   \tag{27}
```

Indeed each bracket in (24) has a relative remainder of this size by §6. The originally allowed error is even smaller relative to either leading term, by (17) and $`\lambda_c=\delta`$ times a positive unit.

For rule 3 take logs of absolute values and subtract the two equations at each k. This proves $`\log(\lambda_c/\widetilde\lambda_c)`$ is negligible at the smaller depth, so the multipliers have equal leading exponential and agree as germs, by (21) for the ratio of their units. Likewise $`H_*=\widetilde H_*`$, the signs already agreeing by (27).

For a single depth the log equation first forces the same leading exponential for both multipliers, by division by ka and $`a\to\infty`$. Their orders in (7) then coincide (for $`\nu>1`$ the possibilities as powers of t are $`2/\nu, (\nu+1)/\nu^2`$). Therefore $`H_*`$ has the same power of u on both sides by (17) and (14), so its ratio has a finite nonzero limit. The log equation forces the constant terms of the multiplier units to agree. We now have

```math
                   a\log(\lambda_c/\widetilde\lambda_c)
                        +\log(H_*/\widetilde H_*)\ \text{negligible}.
```

The two coefficients belong to the field in §6: for the second, the powers of u are canceled and what remains in (17) consists of analytic units in the arguments of the chart and the limiting small w roots. Thus (26) gives the exact identities in this case as well.

We may now use common $`v_0,H_*`$. If the two pairs of series $`B_*,D_*`$ differ, take the first degree $`\sigma`$ of disagreement in either. Equation (25), the uniform remainder and (2) imply that $`\Delta=a\,\Delta B_{*,\sigma}-\Delta D_{*,\sigma}`$ is negligible. By (26) both coefficients vanish, a contradiction. Thus the series agree, and so do the convergent expressions (24) for all sufficiently large k and a. Adding back the common affine part of the length gives (3). This proves Theorem 1.

Finally (3) supplies the complete nested observation in each of the inverse theorems listed in §1. If either return exponent is nonconstant, apply the first. Otherwise the connection class (transverse, equal-slope tangent, or remaining tangent) is common by §2 and (19), so the next two inverse theorems give the two further cases of Corollary 2. The diagonal-to-array result itself does not distinguish cases in this last step and covers also exactly linearizable saddles with unequal-slope tangencies. $`\square`$
