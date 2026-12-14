# Splitting a wait in the marked length spectrum of a convex billiard
## Every primitive residue at a nonlinear saddle

*Research draft. Not externally refereed or formally verified.*

> **导读**　固定一个双曲周期轨，在它的一侧取越来越靠近的标号，只读每个标号允许的最大周长。标号与原方向的行列式固定为至少三的整数。以前要限定同余类：各次远行之间的停留时间中，只有一次可以不同。这里去掉这个限制。允许任意原始标号，甚至只给一条任意稀的无穷子列。仍要求两项唯一性和原鞍有非线性；接轨可以相切。确定的是标记轨道附近的解析辛动力学，允许整体反时，不是整张桌子的形状。
>
> 一段共同的等待怎样分拆成两个独立参数？先把一个等待方程移到二重根旁边。旁边有几次不同的等待，决定二重根往哪里分裂。只绕一个分歧值一圈，回来以后，两种位置就落在不同的根上。再用对数的无限单值化层数把两根分开。这样，共有三种动作可以独立固定。对两端求混合导数，中间点就会读出最容易被正反求和抹掉的那部分信息。

### 1. A single sequence

Use the setting of [N, *One sparse sequence at a nonlinear billiard saddle*](one-sparse-sequence-at-a-nonlinear-billiard-saddle.md), §1. For a bounded strictly convex planar billiard with regular real analytic boundary use a positive parameter of period one. Write $`L_{P,Q}`$ for the maximum perimeter of a Q-step polygon with winding P, lifted increments in $`[0,1]`$, and $`\beta(P/Q)=-L_{P,Q}/Q`$ with its continuous convex extension. At a reduced $`v=p/q\in(0,1)`$ suppose:

* The maximizing periodic orbit is unique up to cycling and hyperbolic.
* The increasing minimizing connection is unique modulo time and lift. In the conventions of [N], with ordered lifted periodic sites $`a_j`$, $`a_{j+q}=a_j+1`$, this is the connection from $`a_{ip}`$ to $`a_{1+ip}`$ in phase i, subtracting the corresponding periods and lifts.

**Theorem 1.** Consider two such tables. On at least one, suppose the analytic exponent of the local q-return in hyperbolic normal form is not constant. Fix **any integer** $`d\ge3`$. On an unbounded sequence of relatively prime positive pairs with $`Q\to\infty`$ and $`qP-pQ=d`$, suppose

```math
                 L_{P,Q}-\widetilde L_{P,Q}=O_C(e^{-CQ})
                            \quad\text{for every } C>0.              \tag{1}
```

Then the marked analytic symplectic germs along the periodic and connecting orbits agree up to overall reversal.

This means a symplectic analytic conjugacy of the collision maps on neighborhoods carrying the marked compact sets to one another, or an anti-symplectic analytic conjugacy to the inverse. No global shape assertion is made. The exact lengths suffice. The statement also applies if the determinant takes values in any fixed finite subset of the indicated range.

We use [N], [O, *An odd number of excursions at a nonlinear billiard saddle*](an-odd-number-of-excursions-at-a-nonlinear-billiard-saddle.md), and [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md). In particular we use localization and the action telescope of [S, §2], ordering as there and in its inputs, the regular comparison of [N, §§2–4] and gauge and transport as in [O, §§5,9]. The main argument below treats all $`d\ge4`$, also giving a different proof for the old residues at these d. For $`d=3`$ we simply use [O, Theorem 1]. We make no priority claim.

### 2. The two letters

Choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(pb+1)/q`$. By the determinant and primitivity, on an infinite subsequence

```math
 P=pA+dh,\quad Q=qA+db,\qquad
 A=dn+\sigma j,\qquad \sigma=\pm1,\quad 1\le j<d/2,\quad (j,d)=1.
                                                                    \tag{2}
```

For $`d=3`$ these are the two residues already covered. In the rest take $`d\ge4`$.

Use the coordinates of [O, §2]. The return and its waiting primitive are

```math
 (X_0,Y_0)\mapsto(X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\quad I=X_0Y_0,\quad
 \mu=e^{-\ell},\quad \ell=\Phi(0)>0,\quad
 \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

At a sufficiently long common cut $`(-Rq,Rq+b)`$ the excursion takes
$`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$, and $`dS=r\,dI+s\,dJ`$. Normalize $`I=J=S=0,\ r=s=r_*`$ at the connecting point. Put $`a=-e^{2r_*}`$ and $`\widehat S=S-r_*(I+J)`$.

The d waits in local q-returns have lengths $`k+e_i`$ before excursion i, with

```math
 e=\mathbf1_{\{\sigma=-1\}},\qquad k=n-2R-e,\qquad
 e_i=e\text{ on }d-j\text{ letters }x,\qquad
 e_i=1-e\text{ on }j\text{ letters }y .
```

The cyclic word consists of isolated y's separated by x-runs of lengths
$`\lfloor(d-j)/j\rfloor`$ or $`\lceil(d-j)/j\rceil`$, and agrees with its reversal up to cycling.

Here are details to specify the order, which matters for more than one exceptional wait. As in [S, §2], the d advances converge at their cuts to the normalized connection. Choose a threshold strictly between its block positions at times $`-q`$ and zero, removing the corresponding lift. For lifted polygon sites $`u_i`$, let $`M_l`$ be the first i for which

```math
                      u_{iq+lb}-ip-lh
```

reaches the threshold. The sequence in i is strictly increasing by translate ordering, and these are the d cuts modulo periodicity, since $`M_{l+d}=M_l+A`$. More explicitly the connection of gap zero at time 0 moves to the next gap at phase b since $`bp\equiv-1\bmod q`$; the subtraction of h restores gap zero. The threshold convention singles out exactly the same time shift in every limiting excursion. Ordering gives

```math
  \lfloor rA/d\rfloor\le M_{l+r}-M_l\le\lceil rA/d\rceil
```

since the relative translation with time $`iq+rb`$ and lift $`ip+rh`$ has numerator $`id-rA`$. Thus $`M_l`$ is a translate of a mechanical word of cuts: the errors $`M_l-lA/d`$ have range strictly below one in a period, so $`M_l=\lfloor lA/d+\delta\rfloor`$ for some $`\delta`$. Taking differences and subtracting $`2R`$ gives the waits. The exceptional positions are the crossings of unit levels by an affine function of slope $`j/d`$ (with a half-open convention also for the negative sign), so consecutive ones have distances $`\lfloor d/j\rfloor`$ or $`\lceil d/j\rceil`$. Shifts by $`A/d`$ modulo one permute the d intervals of intercepts, and reversing the differences only changes the intercept; a ceiling instead of a floor can be implemented by an intercept change on this finite set. This proves the assertions.

In particular there is at least one run of length at least two. Among x positions there are **exactly two** possible counts $`n_i^{\rm ext}`$ of y neighbors:
* If some run is a singleton, the lengths are one and two, both present; the counts are 2 and 1.
* Otherwise the counts are 1 and 0. Indeed some run has length at least three: all lengths two would give $`d=3j`$, excluded.

At transversality set $`\nu=1`$. Otherwise [S, (4)] gives the odd contact order $`\nu\ge3`$ and constants $`c,M>0`$ in

```math
 J=MI+c^{-\nu}(s-r_*)^\nu+O(I^2,I(s-r_*),(s-r_*)^{\nu+1}),\qquad
 r=r_*-M(s-r_*)+O(I,(s-r_*)^2).
```

Use reversal to take $`M\le1`$. Write

```math
 \begin{gathered}
 t=\mu^k,\quad\tau=t^{1/\nu},\quad a_i'=a\mu^{e_i},\\
 f_i(X)=X(\log(X/a_i')-1)+(T+e_i)\Omega(tX)/t,\qquad
 s_\tau(X,Y)=\widehat S(tX,tY)/t,\\
 \mathcal V=\operatorname{stat}\Big\{\sum_i f_i(X_i)
                   -\sum_i s_\tau(X_i,X_{i+1})\Big\},\\
 -L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q=t\mathcal V\qquad(T=k).
 \end{gathered}                                                     \tag{3}
```

These are [S, (5)] with the indicated waits, at the measured extrema. At a singular projection use stationary auxiliary variables on the edges. The physical actions satisfy $`X_i\to a_i'`$. As in [N, (4)–(5)] we read $`\beta(v),\beta'_+(v),\ell,a`$ in order, using $`\mathcal V\sim-\sum_i a_i'`$. At transversality the error in that equivalent is $`O((1+k)t)`$; at tangency the next term is

```math
       -\frac{c\nu\tau}{\nu+1}\sum_i |a'_{i+1}-Ma'_i|^{1+1/\nu}.
                                                                    \tag{4}
```

This follows by the stationary projection as in [S, (13)] since the graph roots have their real leading values, including zero. The sum is positive by the two orientations across letters. Thus the case and $`\nu`$ are determined.

### 3. A finite device for unresolved edges

We detail a slight strengthening of the box argument in [O, §4]. Suppose small variables v solve

```math
                         v_i^\nu=G_i(v) .                           \tag{5}
```

Use a fixed small polydisc of radius r and the absolutely converging series norm there (absolute coefficients weighted by r to total degree). The $`G_i`$ are analytic on a larger polydisc and sufficiently small in supremum there; in our uses they tend uniformly to zero on the larger polydisc. Other parameters vary analytically. For any analytic reading H on the same larger polydisc there is a monic polynomial of degree $`\nu^{\#v}`$ with analytic coefficients whose roots are **exactly** the values of H at the small solutions, disregarding multiplicities.

In fact decompose a series as $`f=P f+\sum v_i^\nu Q_i f`$ by removing the first offending power from each monomial not in the box of individual exponents below $`\nu`$. The $`Q_i`$ have norms at most $`r^{-\nu}`$. With $`B=\sum G_i Q_i`$, reduce by $`P(1-B)^{-1}`$. Form the matrix $`M_H`$ with rows the reductions of H times each box monomial. Evaluation columns of solutions give eigenvectors as in [O]. To see the converse, first use small nonzero constants $`G_i`$: the evaluation columns form an invertible tensor Vandermonde matrix. This persists on an open neighborhood by simple-root continuation. There the matrices commute, satisfy $`M_{v_i}^\nu=G_i(M_v)`$, and $`M_H=H(M_v)`$, by evaluation. The identities continue to all sufficiently small $`G_i`$ by interpolation on a complex line from those constants. Indeed in the row norm weighted by $`r^{\deg(\text{column})-\deg(\text{row})}`$ with absolute row sums, $`\|M_{v_i}\|\le r/(1-\|B\|)`$, strictly within the larger radius. Thus the series substitutions also continue. Simultaneous triangularization puts genuine solutions on the diagonals, small by (5) (use the same bound on a slightly larger intermediate disc). The characteristic polynomial proves the assertion. With no variables use just the linear factor.

Consequently a common reading at each point of an open patch propagates by the vanishing of the resultant, as long as the charts persist. On overlaps it suffices that all the small solutions in the first representation are included in the next. We need not continue any particular critical branch. If some variables use simple prescribed roots, they are first eliminated by analytic substitution; (5) and its box are used for the remaining variables.

Two further details will be useful. When $`G_i=0`$ at zero scale parameter, any fixed coefficient in that parameter of the value polynomial uses only finitely many Taylor coefficients of the equations and H at zero scale and $`v=0`$: truncate the Neumann series and note that each reduction can lower degrees by at most $`\nu`$. Also, scaling the variables by a common constant and changing both sides of (5) accordingly just conjugates the matrices by a diagonal change on the monomials, apart from any scalar change in H. This follows directly from the reduction rule and applies to coefficients on any sufficiently small common domain.

### 4. The first separation

Let l be the least positive order of a nonconstant term of either $`\Phi`$, and write $`\Phi(I)=\ell+gI^l+\cdots`$ on each side. Replace $`Tt^l`$ by a small parameter $`\theta`$. At scale zero, write $`x_i=x,y`$ for the respective letters, with

```math
 h_\theta(x_i)=\log(-a_i'),\qquad
 h_\theta(X)=\log(-X)+g\theta X^l,\qquad
 D_i=h_\theta'(x_i).                                                \tag{6}
```

Initially $`g=0`$ is allowed on one side. The $`D_i`$ are nonzero.

**Physical charts.** At transversality and at $`M<1`$ use [N, Lemma 2]. We spell out the only change to the small-edge calculation there. For $`M=\mu`$, every edge from a to $`\mu a`$ at zero parameter is small; no two are adjacent. Each neighboring regular root $`b_i=(a_{i+1}'-\mu a_i')^{1/\nu}`$ is negative. Hence, with $`\theta=\tau z`$, after division by $`\tau`$ the equations for the small roots $`W_i=(s_i-r_*)/(c\tau)`$ scaled by $`\tau^{1/\nu}`$ have nonzero right sides at zero parameters, namely $`-\mu ac(b_{i-1}+\mu b_{i+1})<0`$. Before scaling, after eliminating actions and regular edges, the equations are

```math
    W_i^\nu=H(\theta)+\tau F_i(\boldsymbol W,\theta,\tau),
                       \qquad F_i(0,0,0)<0 ,
```

with the same opening $`H=x_{i+1}-\mu x_i`$ for all these i. The functions are analytic by [N, (7)]. Thus the initial real choices are simple in the divided system. Once $`g\ne0`$ is common, on the side $`H(\theta)\le0`$ these roots continue together: the negative real fixed-point equations use roots of magnitude comparable to $`(|\theta|+\tau)^{1/\nu}`$, with derivative matrix $`O(\tau/(|\theta|+\tau)^{1-1/\nu})=o(1)`$. A fixed box of that scale about zero maps into itself. This justifies the same continuation as for one small edge.

For $`M=1`$ take the symmetric generator of [O, (5)] with $`(s-r)/2=c\tau w`$:

```math
 \begin{gathered}
 s_\tau=c\tau\operatorname{stat}_w
      \{D_\tau(X+Y,w)+w(Y-X)\},\qquad
 D_\tau(\Gamma,w)=-w^{\nu+1}/(\nu+1)+O(\tau),\\
 w_i^\nu=X_{i+1}-X_i+E_\tau(X_i+X_{i+1},w_i),\quad
             E_\tau=\partial_w D_\tau+w^\nu=O(\tau w,\tau^2),\\
 m_i=\partial_{X_i}\sum s_\tau
      =c\tau\{w_{i-1}-w_i+D_{\tau,\Gamma,i-1}+D_{\tau,\Gamma,i}\}.
 \end{gathered}                                                     \tag{7}
```

The derivatives in the last line are at fixed auxiliaries. The equations for X are $`f_i'=m_i`$. Choose on each x-to-y edge the simple limiting real root $`W=(y-x)^{1/\nu}`$ and on each y-to-x edge its negative. Call an internal x-to-x edge **marked** if its ends have different external counts. These are just the edges from an end of a run of length at least three to its interior, in either orientation. For them retain simple roots too, as follows. All other internal edges use free variables v near zero.

Put $`u=\tau^{1/\nu}`$. Use $`X_i=x_i+\tau U_i`$ and $`w_i=u b_i`$ on marked edges. Divide the log equations and the marked edge equations by $`\tau`$, after removing the common leading values. At $`u=0,v=0`$, for x vertices and then for marked edges the equations give

```math
   D_x U_i=-c n_i^{\rm ext}W,\qquad
                  b_i^\nu=U_{i+1}-U_i\ne0.                        \tag{8}
```

Indeed $`t=o(\tau)`$ and $`E_\tau/\tau`$ vanishes there. Equations on y vertices have nonzero pivots too. Use real odd roots in (8). These triangular equations give analytic implicit solutions, including for small v. They include every physical extremum at large n, since the auxiliary variables on internal edges tend to zero, $`X_i-x_i=O(\tau)`$ and (7) then forces (8) on the marked edges. The unresolved equations in v have form (5) with right sides $`O(\tau)`$. In particular we did not need to decide which zero at full contact persists as a real maximum.

Take the value polynomials of §3 for (3), or the single analytic values where applicable. At a tangency first use $`u,z=\theta/\tau`$ for both sides. Their resultant vanishes identically: on the measured sequence at least one difference is superexponentially small after division by t and the others are bounded. In a nonzero analytic series the substitution $`z=k\tau^{\nu l-1}`$ gives a first power of u times a nonzero polynomial in k, which cannot have that size. Terms of equal degree have distinct k-powers, and the convergent remainder is smaller by a power up to polynomial factors. At transversality use t and $`\theta=k t^l`$ in this argument. At tangency the only z-dependent term at order $`\tau`$ is $`zg\sum_i (a_i')^{l+1}/(l+1)`$ by (3) and stationarity of the zero-scale waits; all the graph terms there have fixed limits after division by $`\tau`$, independently of unresolved roots. Thus g is common and nonzero, as also follows at transversality by differentiating in $`\theta`$ at zero.

Continue to small fixed $`\theta`$ on the side specified above if necessary. At equal slopes the value polynomial was already analytic in $`u,\theta`$. As in [N, (10)] put

```math
 \rho=y/x,\quad \rho_0=\mu^{1-2e},\qquad
 z_0=g\theta x^l=\frac{\log(\rho/\rho_0)}{1-\rho^l},\qquad
                       D_x^{-1}=x/(1+l z_0).                       \tag{9}
```

The ratio varies on an interval, and the logarithm has infinite monodromy, so $`\rho,z_0`$ are algebraically independent there. At tangency the coefficient at order $`\tau`$ is (4) with $`x_i`$ in place of $`a_i'`$, even when the internal projections are multiple. After scaling by $`|x|^{1+1/\nu}`$ it has, up to the common factor, the form

```math
       c\{(d-2j)|1-M|^{1+1/\nu}
             +j|\rho-M|^{1+1/\nu}+j|1-M\rho|^{1+1/\nu}\}.
```

The finite nonzero branch set $`\{M,1/M\}`$ determines M since $`M\le1`$; the terms add at coincidence. Then c is known.

**Regular comparison.** In the transverse or unequal-slope case [N, §4] now applies, with the following replacements. The wait power in [N, (11)] has sum $`(d-j)x^r+jy^r`$. A symmetric leading test U is read as $`(d-2j)U(x,x)+2jU(x,y)`$; if zero it vanishes by homogeneity and first continuing to $`y=x`$. The cyclic gradient of a skew test P is zero on y, on singleton x's and inside each run. On the two ends of each nonsingleton run it has opposite entries with magnitude up to sign $`B_P=P_1(x,y)-P_1(x,x)`$. If there are $`b'`$ such runs, the unsigned contraction of two skew gradients is $`2b'B_P B_Q/D_x`$, and with a general second function L it is $`b' B_P B_{L-L^{\rm tr}}/D_x`$. Here $`b'>0`$. Reversal invariance for the interpolation follows from §2. These are all changes to [N, (11)–(15)] and the subsequent comparison: by (9) the waiting, symmetric and mixed coefficients separate. In particular at unequal slopes the first projected discrepancy is polynomial by the branch test at M, then skew by the symmetric test, and its contraction with the leading nonsymmetric edge excludes it. The same gauge and transport give the conclusion in these cases.

**Free displacements.** Henceforth $`M=1`$. Replace the waits by

```math
 f_i(X)=X(\log(-X)-1-\Lambda_i)+(T+e_i)\Omega(tX)/t,\qquad
              \Lambda_i=h_\theta(x_i),\qquad T=\theta/t^l.           \tag{10}
```

The common-value conclusion holds with $`x,y,\theta`$ independent on an open set. Indeed the chart with (8) and the remaining box persists. Each coefficient in u of the resultant is algebraic in $`x,y,\theta`$: in (10) the logarithms combine into $`\log(X/x_i)`$, analytic at $`X=x_i`$ with algebraic Taylor coefficients, and §3 needs only finite jets. Under $`x,y\mapsto a'x,a'y,\ \theta\mapsto(a')^{-l}\theta,\ t\mapsto t/a'`$ the critical expression scales by $`a'>0`$, since the unscaled actions stay fixed and w scales by $`(a')^{1/\nu}`$. By §3 the resultant scales by $`(a')^{r_1r_2}`$ for the two polynomial degrees $`r_1,r_2`$. Thus each u-coefficient is homogeneous, of degree $`r_1r_2+i/\nu^2`$ at order i. After division by the corresponding power of $`|x|`$ it is algebraic in $`\rho,z_0`$. By (9) it vanishes identically: a nonzero algebraic germ would give a nonzero polynomial constant term in a minimal equation after clearing denominators, vanishing on the logarithmic arc. This proves the assertion by convergence.

### 5. A loop at a fold

Give the two external counts on x different colors, retaining one color for y. We prove:

**Lemma 2.** The value polynomials continue to have a common root in (10) when the three colors have independent base actions and $`\theta`$ is also independent. More precisely, this holds on an open patch with the three actions distinct, for all sufficiently small positive t. The edges between colors use simple limiting roots of
$`w^\nu=X_{\rm next}-X_{\rm current}`$, the same in both tables, and for each color pair the two orientations use opposite roots. Edges within a color may use any of the small solutions of (5).

The last sentence means no restriction in forming the polynomials. We do not assert that every choice gives equal values.

**Proof.** First keep the two old displacements, varying x independently of y and $`\theta`$ as allowed in §4. Choose $`x_*<0`$ close to the original x and set

```math
        \theta_c=-1/(lg x_*^l).
```

Then $`h_{\theta_c}'(x_*)=0,\ h_{\theta_c}''(x_*)=-l/x_*^2`$. Take y strictly negative and separated from $`x_*`$, so $`h_{\theta_c}'(y)\ne0`$. Use the analytic local coordinate $`\chi`$ given by

```math
     \chi(0)=x_*,\qquad \chi'(0)>0,\qquad
 h_{\theta_c}(\chi(r))=\Lambda_c-r^2,\qquad \Lambda_c=h_{\theta_c}(x_*).
```

Reach $`x=\chi(r_0)`$ with small fixed $`r_0>0`$, $`\theta=\theta_c`$. This is an ordinary continuation: first move x at small $`\theta`$, then use a path in $`\theta`$ avoiding the two zero pivots in (6). Along it (8) keeps simple nonzero marked roots; the two orientations for any one ordered pair of counts remain opposite, even if complex. The exterior roots are unchanged at fixed $`x,y`$. On any such compact path the remaining box is uniformly small for small t.

Keep $`\theta=\theta_c`$ and $`\Lambda_y=h_{\theta_c}(y)`$. We take the common x displacement to $`\Lambda_c-\tau L`$ with a large fixed positive L, make a loop in a variable z with

```math
                        \Lambda_x=\Lambda_c-\tau z ,
```

and come back. In the transition region put

```math
 X_i=\chi(\sqrt{\tau}\,b_i)\quad(i\text{ of old color x}),\qquad
 X_i=y+\tau U_i\quad(i\text{ of color y}).
```

Define $`W_*=(y-x_*)^{1/\nu}`$ on the exterior choice, $`F_n=-cn W_*`$ for the two possible counts n. At zero scale and unresolved variables $`v=0`$, the x equations divided by $`\tau`$ read

```math
                     b_i^2=z-F_{n_i^{\rm ext}} .                    \tag{11}
```

Indeed $`z-b_i^2=m_i/\tau+o(1)`$ by (7), (10). The y equations have their ordinary pivots after division. At each marked edge use $`w_i=\tau^{1/(2\nu)}B_i`$; at the limit

```math
                    B_i^\nu=\chi'(0)(b_{i+1}-b_i).                 \tag{12}
```

Take at L the positive square roots in (11), with L larger than both real branch values. Loop once around one of the distinct values $`F_n`$ and not around the other, avoiding both. Along this compact path the two square roots for different counts never agree. The triangular system (11)–(12), with the exterior roots and the y equations, therefore gives analytic charts by the implicit function theorem, in small scale $`\tau^{1/(2\nu)}`$, z locally and v. All unresolved right sides in (5) are $`O(\sqrt{\tau})`$. At return to L exactly one color has exchanged its square root. Opposite marked choices persist, since the leading difference in (12) is reversed on all edges with reversed counts.

We check the matching to the regular regions; this also specifies the initial roots in (12). On both straight portions use

```math
 r_0\ge r\ge\sqrt{\tau L},\qquad
 \Lambda_x=\Lambda_c-r^2,\quad s=\tau/r^2,\qquad
 X_i=\chi\big(r(\epsilon_i+s U_i)\big) \quad(i\text{ of old color x}).
```

On entry all $`\epsilon_i=1`$; on exit one count has sign $`-1`$. For y keep the substitution above. At $`r=s=0,\ v=0`$, after division by $`\tau`$, the x equations are

```math
                       -2\epsilon_i U_i=F_{n_i^{\rm ext}} .
```

Indeed the rest from the higher waiting powers divided by $`\tau`$ is $`O(t/\tau)`$. On entry put $`w_i=(rs)^{1/\nu}B_i'`$ on marked edges and divide by $`rs`$. The difference of the two $`\chi`$'s is divisible by $`rs`$, and $`E_\tau/(rs)`$ is analytic in the fractional parameters and vanishes at zero by (7). The limiting right side is
$`\chi'(0)(U_{i+1}-U_i)\ne0`$. On exit put $`w_i=r^{1/\nu}B_i'`$ instead and divide by r; the limit is $`\chi'(0)(\epsilon_{i+1}-\epsilon_i)\ne0`$. On both portions one has analytic implicit charts for small $`r^{1/\nu},s^{1/\nu},v`$. Within a color the difference of the two actions remains $`O(rs)`$ on the larger v disc, so (5) is uniform.

At $`r_0`$ on entry these choices are exactly (8) by the common leading equations, selecting the continued roots there. At $`r=\sqrt{\tau L}`$, the square-root coordinates of (11) are $`\sqrt L(\epsilon_i+U_i/L)`$. At zero scale and $`v=0`$ these are the roots of (11) with the indicated signs, by boundedness of U for L large. The marked equations are identical after multiplying $`B_i'`$ by $`L^{-1/(2\nu)}`$ on entry or $`L^{1/(2\nu)}`$ on exit. Thus we choose the incoming (12) roots by matching, and the outgoing $`B_i'`$ roots by the inverse matching. Opposite orientations still match oppositely. These are equalities of implicit germs for small v, by uniqueness at the simple limiting solutions. Unresolved variables use the same coordinates and the remaining small solutions stay within the common discs. All this works on overlapping open parameter patches: locally one can also vary $`x_*`$ and y, since $`\theta_c`$ has nonzero derivative in $`x_*`$. First choose $`r_0`$ small and L large for the straight portions, then use the compact z loop, shrinking the allowed t and v radii as necessary. Section 3 now propagates the common reading without any simplicity restriction on the unresolved roots.

On exit at $`r_0`$ the new x bases are $`x_1=\chi(r_0), x_2=\chi(-r_0)`$, with the same old displacement. At fixed distinct bases all edges between colors now have nonzero limiting roots. Use the ordinary charts eliminating them and the X equations, with unresolved right sides $`O(\tau)`$. They match the exit charts by uniqueness at fixed $`r_0`$. We have therefore obtained the common reading on an open patch subject only to

```math
        h_\theta(x_1)=h_\theta(x_2),\qquad
           g\theta x_1^l=\frac{\log(x_2/x_1)}{1-(x_2/x_1)^l}.       \tag{13}
```

Indeed $`r_0,x_*,y`$ vary locally; $`x_1,x_2`$ are independent at small $`r_0`$, by $`\chi(0)=x_*,\chi'(0)\ne0`$.

Finally allow the two x bases independent displacements in (10), retaining their old common $`e_i`$. Repeat the coefficient argument of §4 on the outgoing charts, now in $`\tau`$, scaling the three bases together. After division by the power of $`|x_1|`$, the resultant coefficients are algebraic in $`x_2/x_1,y/x_1,g\theta x_1^l`$. The first two ratios vary freely, and the last expression in (13) is transcendental over their rational function field by monodromy at zero of the first ratio. Thus the common reading holds with all four variables free. This proves the lemma. $`\square`$

### 6. Freezing three base actions

We specify the names of the new colors by their positions, not by the choice of loop.

* For run lengths one and two, let B denote y, A the singleton x, C a member of an x pair. There is no edge from A to C. There are B vertices between A and C in both orientations, since both lengths occur in the cyclic list of runs.
* For all lengths at least two, let B denote an x endpoint, A denote y, and C an interior x. Again no A and C touch. There are B vertices between A and C in both orientations, at the two ends of each run of length at least three.

Use the same letters for the eventual frozen action arguments. For color G write $`z_G`$ for its base in (10). Put $`\lambda=1/\theta`$. Multiply the full functional by $`\lambda`$, obtaining

```math
 \begin{split}
 \mathcal H
    &=\sum_i B_i^0(X_i)+\lambda\Big(\sum_i E_i^0(X_i)
                         -\sum_i s_\tau(X_i,X_{i+1})\Big),\\
 B_i^0(X)&=\Omega(tX)/t^{l+1}-g z_G^l X,\qquad
 E_i^0(X)=X(\log(X/z_G)-1)+e_i\Omega(tX)/t ,
                    \qquad (i\text{ of color G}).                 \tag{14}
 \end{split}
```

On internal edges keep w in the graph sum of the functional via (7), with the w equations always taken **before** multiplying by $`\lambda`$.

Continue the common reading for (14) to a neighborhood of $`\lambda=0`$. At $`\tau=0`$ the X pivots at the fixed bases are $`lg z_G^{l-1}+\lambda/z_G`$. Follow a compact path avoiding the finitely many forbidden points. Between colors use the same simple leading choices throughout. Then the unresolved equations remain (5) with right sides $`O(\tau)`$, so §3 applies. At $`\lambda=0`$ the X values depend only on color and solve

```math
              \psi(X_G)=g z_G^l,\qquad
              \psi(X)=\frac{\Phi(tX)-\ell}{t^l},\qquad X_G\sim z_G.
                                                                    \tag{15}
```

In particular the reading is now independent of every unresolved edge. Differentiate the equality of the two zero-order readings in $`z_G`$: by stationarity the derivative is $`-\#G\,lg z_G^{l-1} X_G`$. Hence $`X_G`$ is common, and (15) proves equality of $`\Phi`$, thus also of $`\Omega`$. We can use $`A=X_A,B=X_B,C=X_C`$ as three independent arguments.

For each fixed sufficiently small t there is an open patch on which the next two coefficients of (14) agree for some choices of the internal roots at $`\lambda=0`$. These coefficients are

```math
 \begin{split}
  H_1 &= \sum_i E_i^0(X_G)-\sum_i s_\tau(X_G,X_{G'}),\\
  H_2 &=-\frac12\sum_i
       \frac{( (E_i^0)'(X_G)-m_i)^2}{\psi'(X_G)} .                  \tag{16}
 \end{split}
```

Here i has color G, its successor $`G'`$, and $`m_i`$ is from (7) at the frozen arguments. For internal edges evaluate at a root of $`D_{\tau,w}(2X_G,w)=0`$, using only the indicated color. No local uniqueness at such a root is assumed.

To justify this assertion, fix the three bases and a sequence of nonzero $`\lambda\to0`$. On each table choose solutions with common reading by §3. After subselection the internal variables converge to roots as indicated. At fixed auxiliary variables eliminate X: the Taylor expansion has (16) as coefficients by the diagonal Hessian of the first term of (14). If an internal limiting root has multiplicity r, its distance from the chosen variable is $`O(|\lambda|^{1/r})`$ since the residual in its frozen equation is $`O(|\lambda|)`$. The corresponding change in $`H_1`$ is $`O(|\lambda|^{1+1/r})`$ by stationarity, and in $`H_2`$ it tends to zero. Thus comparison through $`\lambda^2`$ gives (16) equal on the two tables. To make these choices on an open set, choose the finitely many roots as analytic functions of their single color variable on a small generic patch. This is possible by preparation and taking the square-free part over meromorphic germs (or by the one-variable box and its characteristic polynomial). The finite union of common zero sets of the coefficient differences covers the patch, so one pair of choices works identically on a smaller open patch.

### 7. Looking across the middle letter

On an ordered edge between different colors use

```math
       \partial_1\partial_2 s_\tau(B,H)=u(B,H)+v(B,H),\qquad
       (\partial_1\partial_2 s_\tau)(H,B)=u(B,H)-v(B,H),            \tag{17}
```

where H is a neighboring action; the two orientations use opposite leading w roots. The two mixed derivatives on the left are derivatives of the projected functions, not at fixed auxiliary variable.

In $`H_1`$ every edge joins either the same color or B and one of A,C. There are equally many edges of the two orientations for each such pair: this follows by counting entries and exits at the other color. The numbers are nonzero. Thus taking the mixed derivatives for each pair gives

```math
                      u(B,A)=\widetilde u(B,A),\qquad
                      u(B,C)=\widetilde u(B,C).
```

Now take $`\partial_A\partial_C`$ in $`H_2`$. Only B vertices with both kinds of neighbors contribute. For each of these the two derivatives hit separate terms of $`m_i`$. The two orientations of the triple occur equally often: in the first case of §6 count changes in the cyclic two-letter list of run types, and in the second take the two ends of each long run. Each orientation occurs at least once. Thus, apart from a common nonzero factor, the result on either side is

```math
   (u(B,A)-v(B,A))(u(B,C)+v(B,C))
      +(u(B,A)+v(B,A))(u(B,C)-v(B,C)).
```

It follows that

```math
                v(B,A)v(B,C)=\widetilde v(B,A)\widetilde v(B,C).
                                                                    \tag{18}
```

In particular neither comparison sees the choices on any same-color edges.

We make explicit why complex choices after the loop do not introduce an ambiguity here. For each of the two pairs, write $`w_0^\nu=H-B`$ with the leading root specified for the B-to-H direction. At every order in $`\tau`$, the projected expression is a Laurent polynomial in $`w_0`$ with polynomial coefficients in $`B+H`$, by (7) and recursion dividing by $`-\nu w_0^{\nu-1}`$. This remains true of its derivatives. The series is **the same** on the two pairs with these variables: opposite orientation is substitution of $`-w_0`$ and transposition. The equalities obtained on an open patch for each t hold throughout smaller connected simple-root domains by analyticity, since all within-color choices have dropped out. The domains can be taken common as $`t\downarrow0`$, using (15) near the identity. Taking coefficients makes the equalities Laurent identities, in particular (18) in B and two independent $`w_0`$'s. Set the two $`w_0`$'s equal. The formal series ring over the Laurent polynomial domain has no zero divisors, so after at most one overall transposition we have equality of v and therefore of the whole mixed derivative in (17).

There is also no free symmetric one-variable term. Let F be the difference of the projected graph summands after this choice. We have $`F_{12}=0`$ coefficientwise. In variables $`B,w_0`$ this makes $`F_1(B,H)`$ independent of $`w_0`$ since $`\partial_H=(\nu w_0^{\nu-1})^{-1}\partial_{w_0}`$ there. Likewise $`F_2(H,B)`$ depends only on B. Differentiate the $`H_1`$ equality in the frozen color of the original y letter. This color has no internal edges, and appears j times with one incoming and one outgoing edge per occurrence. The possible transposition has not changed their total because the orientation counts agree. Hence the two one-variable functions add to zero. As before take the coefficients on a common patch; in fact these derivatives involve no internal choices at all. Consequently

```math
                 F(B,H)+F(H,B)=0,\qquad F_{12}(B,H)=0
```

as formal identities: the first sum has both derivatives zero and its coefficients have positive homogeneous degree.

Normalize the generator of (7) by the usual gauges, as in [O, §5], removing $`\Gamma^{i-1}w^\nu`$ at weight $`i\nu,\ i\ge2`$, weights $`\nu,1`$ on $`\Gamma,w`$. The gauges add primitive differences in the actions and preserve both identities. If a first normalized difference remained, it would give by stationarity, up to its scale, a nonzero polynomial $`P(B+H,w_0)`$, odd in $`w_0`$. Its least w-power p is positive and not $`\nu`$, so its B derivative at fixed H starts at power $`p-\nu\ne0`$ near $`w_0=0`$ for generic B. This contradicts the second identity. Normalization can be done to any finite order; the formal gauge converges by [O, §9], using the first logarithmic coordinates on the real ray $`I=-s^\nu,\ J=-d_0 s^\nu,\ 0<d_0\ne1`$, which are analytic in s by simple projection. Equality of series on the nonsingular graphs is therefore analytic equality. Transport through the phases and along the finite excursion as in [S, §8] proves the asserted local conjugacy. $`\square`$

The critical-value continuation in this proof is only a way of separating parameters of the measured series. In particular at the fold and in (14) it is neither necessary nor asserted that a continued stationary point represents a maximizing billiard polygon. The two uses of logarithmic independence and the nonzero pivot of (15) are reasons for requiring nonlinearity of the original saddle.
