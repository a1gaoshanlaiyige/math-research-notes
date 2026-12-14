# The outer sheets of a double Farey test
## Characteristics between two rays at a tangent billiard connection

*Candidate proof. Not externally peer reviewed.*

**导读。** 两次远行的标长反演有个选支问题。恰线性的原鞍、相切且两侧等斜时，观测可能选中一条离开中央解的分支。这里把所有这样的外支连到同一个代数曲线，再转到一处角点。在那里，两个 Laurent 投影的和满足一阶输运方程；源项是常数模的导数。沿着横过两条已知射线的短特征线积分，若首项因奇偶性抵消，就在下一阶得到严格同号的矩。于是不用指定观测选中了哪种匹配。合用两族标长，原鞍不必有非线性项，优选连接也不必横截；仍须双曲性和两个唯一性条件。

### 1. The measurements

We use the conventions and notation of [M, *Matching two normal charts at a tangency of equal slopes*], §§1–2. A bounded strictly convex planar billiard has regular real analytic boundary, positively parametrized with period one. Use maximum perimeters $`L_{P,Q}`$ of Q-step polygons with winding P and lifted increments in $`[0,1]`$. At a reduced $`p/q\in(0,1)`$ assume a unique maximizing orbit up to shift, hyperbolic, and a unique increasing minimizing connection modulo time and lift, as specified in [M, §1]. Take

```math
0<b<q,\quad pb\equiv-1\bmod q,\quad h=(1+pb)/q,
  \qquad (P_d,Q_d)=(p A_d+dh,q A_d+db),
  \qquad A_1=n,\quad A_2=2n+1.
```

For each d used we retain any unbounded set of positive integers n, and at each such n, any unbounded set of positive integers m. The observation is

```math
L_{mP_d+H_d,mQ_d+B_d},\qquad
        0<B_d<Q_d,\quad Q_d H_d-P_d B_d=1 .                         \tag{1}
```

In comparing two tables we allow errors $`O_{d,n,C}(e^{-Cm})`$ for every $`C>0`$.

**Theorem.** In the class with exactly linearizable q-return and tangent connection of equal slopes, the family $`d=2`$ alone determines the marked analytic symplectic germ along the periodic and connecting orbits up to overall reversal. There is no further sign restriction.

**Corollary.** Under just hyperbolicity and the two uniqueness assumptions above, the two families $`d=1,2`$ together give the same conclusion.

Indeed [R, *Passing through a resonant ray of a billiard connection*], Theorem 1, detects the class of the theorem and proves the conclusion on its complement. Reversal means an anti-symplectic conjugacy to the inverse in place of a symplectic conjugacy on neighborhoods of the marked compact sets. We make no claim of global shape rigidity, nor of the existence of a billiard with the exact linearizability in the theorem.

**Inputs for the theorem.** We rely on [M, §§2–8] with its stated inputs, using the matching charts and the proof on the central sheet. We also use the variation calculation in [O, *The one short wait inside a double Farey test*], (13), and the fixed-target equations in [T, *The short wait at a tangent connection of unequal slopes*], Lemma 3. We give their specializations below. We do not use [R] for the theorem.

### 2. From a selected extremum to an analytic sheet

For $`d=2`$, $`(H_d,B_d)=(pn+h,qn+b)`$. We recall the variables in [M]. After choosing common cuts with parameter R, the q-return is linear with multiplier $`0<\mu<1`$ on the contracting axis. Put

```math
t=\mu^{n-2R},\quad \tau=t^{1/\nu},\qquad
   x=-e^{2r_*}<0,\quad y=\mu x,\quad H=y-x,\quad u_*=H^{1/\nu}.
```

Here $`r_*`$ is the common limiting log coordinate; the contact order $`\nu\ge3`$ is odd. In the excursion from $`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$ put

```math
\begin{gathered}
 I=tX,\quad J=tY,\quad U=(r-r_*)/(c\tau),\quad W=(s-r_*)/(c\tau),
 \quad w=(W-U)/2,\quad\Gamma=X+Y,\\
 D=\frac{\mathcal D(t\Gamma,c\tau w)}{ct\tau},\qquad
 \mathcal D(I+J,(s-r)/2)=S-r_*(I+J)-(s-r)(J-I)/2,\quad dS=r\,dI+s\,dJ .
 \end{gathered}
```

With $`c>0`$ as in [M, (3)] this gives

```math
D=-w^{\nu+1}/(\nu+1)+O(\tau),\qquad
       X-Y=D_w,\quad U=D_\Gamma-w,\quad W=D_\Gamma+w.               \tag{2}
```

Our common constants $`\mu,r_*,\nu,c`$ and the central normal form are recovered as in [M, §2] without the sign condition. We use $`J_c=ct\tau Z`$ in this central normal form, and its known multiplier and corrected action $`\lambda(Z),N_0(Z)`$ of [M, (7)], with $`N_0(0)=D_*`$, the centered cost at the marking $`(P_2,Q_2)`$. For every retained sufficiently large n these are analytic germs in Z, with $`0<\lambda(0)<1`$.

The observed word is $`C(AB)^m`$ by [M, §2]. The regular excursions A and B have limiting action pairs $`(x,y)`$ and $`(y,x)`$; C has $`(x,x)`$, with $`w\to0`$, uniformly as n increases. We will **not** use uniqueness of a zero in [M, (8)]. Use both charts of [M, Lemma 1], with $`\xi_i\eta_i=Z,\ dX\wedge dU=d\xi_i\wedge d\eta_i`$, $`i=A,B`$. The ordinary step from i to the other index $`i'`$ is

```math
(\xi,\eta)\mapsto(l_i\xi,\eta/l_i),\qquad
                l_i=\tau\Lambda_i(Z),\qquad l_A l_B=\lambda ,
```

with the $`\Lambda_i`$ units near zero in $`Z,\tau`$. At C use chart B on departure ($`\xi_B`$ near a fixed nonzero value, $`\eta_B`$ small), chart A on arrival ($`\eta_A`$ near a fixed nonzero value, $`\xi_A`$ small). Both are regular there by [M, (9)–(11)] in the nonsingular graph coordinates $`X,w`$ or $`Y,w`$, through $`\tau=0`$.

Every measured extremum uses these transfers. Indeed the regular points are in ordinary chart neighborhoods by the uniform limits, and along each step we can prescribe $`\xi_i,\eta_{i'}`$, in the bounded parts of the two charts in [M, Lemma 1]. The complementary coordinates $`\eta_i,\xi_{i'}`$ are small. The two matching equations $`Y_i=X_{i'}`$ and $`\log(Y_i/y_i)=c\tau(W_i+U_{i'})`$, with $`y_i=y,x`$ respectively, determine them uniquely: at $`\tau=0`$, with complementary coordinates zero, $`Y_i`$ has nonzero $`\eta_i`$ derivative and $`X_{i'}`$ nonzero $`\xi_{i'}`$ derivative by [M, (9)]. Thus the chart solution is the given one. In particular Z is common. Solving for $`\eta_A,\xi_B`$ at given $`w,Z,\tau`$ separately on the two charts, the two equations for a closed word are

```math
\begin{aligned}
   F&=X_A(w)-Y_B(w)-D_w(X_A(w)+Y_B(w),w)=0,\\
   \zeta&=\frac{\xi_A}{l_B\xi_B}
           =\frac{Z}{l_B\eta_A\xi_B}=\lambda(Z)^m .                \tag{3}
 \end{aligned}
```

In particular Z tends to zero as m increases at fixed sufficiently large n: it is small uniformly from the chart positions, $`\lambda=O(\tau^2)`$ throughout, and the outer factors are bounded.

Use $`\alpha=t r\,dX=ct\tau\eta\,d\xi+dV_i`$ on each chart and let $`N_i(Z)`$ be the single-step corrected actions in [M, §4], $`N_A+N_B=N_0`$. On a local arc of (3)'s first equation put

```math
\mathcal L=N_B+V_A(C)-V_B(C),\qquad
         d\mathcal L=-ct\tau Z\,d\log\zeta .                       \tag{4}
```

As in [M, (13)–(14)], the centered cost is $`\mathcal L+m N_0`$ on the word. These are identities along the arc and do not require the projection to be regular at its origin.

**Lemma 1.** For each retained sufficiently large n there is a common Puiseux germ $`\zeta(Z)`$ in the two tables on some matching branches.

**Proof.** At $`Z=\tau=0`$, $`F=w^\nu`$. Choose a fixed small disk in w enclosing precisely these $`\nu`$ zeros with multiplicity, with the count maintained for small $`Z,\tau`$ by the boundary inequality. For fixed sufficiently small positive $`\tau`$, the second expression in (3) for $`\zeta`$ solves for Z analytically in $`w,\zeta`$ near $`\zeta=0`$; the $`\zeta`$-derivative is nonzero. On substitution into F use preparation and the Puiseux theorem (equivalently take the square-free part over the meromorphic germs and continue around the punctured disk, then remove the bounded singularities after a finite power substitution). The resulting arcs at $`\zeta=0`$ include all the measured points for large m. By subselection use one arc per table and a common parameter $`u=\zeta^{1/J}`$, positive on the observed sequence; J here is a positive integer. On each arc $`Z=u^J`$ times a unit, and $`\mathcal L`$ is analytic in u.

Putting $`v=\lambda(0)^{m/J}`$, one has $`u=v\,B(v,m v^J)`$ with B analytic and $`B(v,0)=1`$. In fact take the J-th root of (3), using the real positive root on the sequence, and solve

```math
B=\exp\left(\frac{m v^J}J B^J
           \frac{\log(\lambda(Z(u))/\lambda(0))}{u^J}\right).
```

Here $`u/v\to1`$ first follows from (3) and exponential smallness. The centered value less $`mD_*`$ is analytic in $`v,mv^J`$. A first differing weighted degree gives $`v^i`$ times a nonzero polynomial in m, impossible under the precision of (1). Indeed different powers of the second variable give distinct powers of m at fixed degree, and the convergent remainder is smaller along this sequence. Setting the second variable to zero gives equality of $`\mathcal L(u)`$. Equation (4) gives equality of $`Z(u)`$, proving the assertion by inversion. $`\square`$

### 3. Central and outer sheets

Fix a sufficiently small negative real $`Z_*`$. At $`\tau=0`$ the roots of the first equation in (3) are simple there. Besides $`w=0`$, they satisfy

```math
w^{\nu-1}=-2Z_*/u_*^2\,(1+o(1))
                          \quad (Z_*\to0).
```

Indeed F is odd in w at zero scale by transposition of the two base charts, and by [M, (11)] and the expansion following it
$`F=w^\nu+2Z w/u_*^2+O(Zw^3,Z^2 w)`$ there. This also proves simplicity by rescaling. For each retained late n the common germ of Lemma 1 can be continued to a fixed small disk about $`Z_*`$ on some pair of these simple sheets. In the common parameter disk about $`Z=0`$, the discriminants of the prepared polynomials at fixed $`\tau`$ are not identically zero by simplicity at $`Z_*`$. Avoid their isolated zeros in continuing from a small regular point. By subselection one pair at $`Z_*`$ works for infinitely many n. The two functions $`\tau\zeta`$ on these sheets are analytic in $`Z,\tau`$ through $`\tau=0`$, and coincide.

We describe the limit in the coordinates of [M, §5]. In the A chart take a Laurent variable v such that

```math
\begin{gathered}
 W=u+v+b'/v,\qquad W^\nu=H+T(v)+T(b'/v),\quad
       T(v)=\sum_{j=1}^\nu t_j v^j,\quad H=[W^\nu]_0=y-x,\\
       X=x-T(v),\qquad Y=y+T(b'/v),\qquad
       Z=b't_1,\qquad u\to u_*,\quad b'\to0 .                      \tag{5}
 \end{gathered}
```

Thus $`v=\rho v'_A,\ b'=-\rho^2`$ in the balanced notation of [M, (15)–(16)]. We use subscripts $`0,+,-`$ for zero, strictly positive and strictly negative Laurent terms. The B chart is the transpose: with $`v=\rho/v'_B`$, it has $`w_B=-W(v)`$ and interchanges X and Y. At matching, put $`v_+=\rho v'_A,\ v_-=\rho/v'_B`$. Then

```math
W(v_\pm)=\pm w,\qquad
       X(v_+)=Y(v_-),\qquad X(v_-)=Y(v_+),\qquad
       \left.\tau\zeta\right|_{\tau=0}=\frac{Z\,v_+v_-}{cx\rho^4}.   \tag{6}
```

The last identity is [M, (17)], on the step from B to A.

Near $`Z=0`$, both $`v_\pm`$ use the small inverse of W, $`v_\pm=b'/(\pm w-u)+O((b')^2)`$. The product $`v_+v_-/(b')^2`$ is analytic in $`Z,w^2`$, with nonzero derivative in $`w^2`$ at zero since its limit is $`1/(u_*^2-w^2)`$. Thus our two limiting roots agree up to sign, by shrinking the starting disk as necessary. If they are nonzero we reverse one table if needed so as to match them. Under reversal the observable is preserved on the corresponding transposed sheet, not necessarily on the original sheet: this follows by interchanging $`\xi,\eta`$ and A,B as in [M, §4]. In (6) the roles of $`v_+,v_-`$ interchange.

If both limiting roots are zero, the central argument of [M, §§5–8] gives the theorem. To specify precisely why the earlier sign condition is immaterial here, we have equality of the analytic observables (7) and (12) of [M] on a fixed open patch with $`Z\ne0`$, the latter after multiplying by $`\tau`$, with the regular matched point tending to its solution $`w=0`$ in (19) there. On this patch every finite scaled interpolation used in [M, §6] has the unique local matching near that solution, by its simple pivot. The central branch is invariant under transposition in the indicated sense. Consequently [M, (20)–(21)] and the continuation to the equator hold unchanged. For the central root at zero scale the differentiated identities continue around the puncture to small positive Z: the base root is identically zero, its pivot is nonzero on a punctured disk, and only finite differentiations are involved. No interpolation has to reach $`Z=0`$ on this branch at positive $`\tau`$. Condition (2) of [M] was needed for the **selection** leading to this patch; it is not needed for the differential identities or the contradiction there.

It remains to treat a common nonzero limiting root, which we call the outer case.

### 4. The linear test on an outer sheet

As in [M, §6] normalize the gauge through any finite weight by removing $`\Gamma^{i-1}w^\nu`$ at weight $`\nu i`$, $`i\ge2`$. Each gauge adds a primitive difference and preserves the readings; its normal charts may be transported and rescaled, which leaves (3)'s ratio unchanged. A gauge tangent to the identity in log origins changes the scaled w by $`O(t/\tau)`$, so it preserves the limiting choice of sheet. Suppose the first scaled discrepancy is $`\tau^{N-\nu-1}P`$, with $`P(\Gamma,w)`$ a nonzero weight-N polynomial, weights $`\nu,1`$ and $`N>\nu+1`$.

P is odd in w. Indeed, by the central first variation in [M, §6], for

```math
p(v)=P(X(v)+Y(v),W(v)),\qquad G(x,y,Z)=[p]_0               \tag{7}
```

the even part must have zero G on $`y=\mu x`$ near $`Z=0`$. The sum of its two chart readings there is twice its reading, while the odd part cancels. This excludes any even part by the unmixed case following [M, (22)]: after homogeneous continuation to $`u=0,\ b'=-1/4`$, a first mean-degree term would be symmetric with vanishing mixed derivative, and could not vanish on that ray. Zero G identically would give the zero polynomial on putting $`b'=0`$. In this argument and below the first comparison is just an integral of the derivative along an interpolation: all limiting choices at our initial patch are simple, so a coefficient of the first differing weight tests the derivative at the base. No matching equation at a deformed maximum is used for the interpolation.

**Lemma 2.** On the outer sheet (6) one has

```math
Q=G+[p]_+(v_-)+[p]_-(v_+)=0 .                    \tag{8}
```

**Proof.** We include signs since the projections are evaluated at the opposite ends from a direct substitution in (3). For an infinitesimal variation of scaled D in direction P, denote variation by $`\delta`$, at fixed Z. On the sheet use

```math
\mathcal L+J_c\log\zeta .
```

Its derivative in Z is $`ct\tau\log\zeta`$ by (4). We claim that its variation divided by $`ct\tau`$ has limit $`-Q`$ at the base.

In fact write $`\alpha=ct\tau\eta_i\,d\xi_i+dV_i+R_i\,d\epsilon`$ on the total chart, with $`\epsilon`$ the perturbation parameter. The calculation of [O, (13)] gives

```math
\delta N_i-J_c\delta\log l_i
       =R_{i'}\circ\mathcal N_i-R_i-ct\tau p_i ,
```

where $`p_i=P(\Gamma_i,w_i)`$ on the current chart. This follows from the corrected action differential, since the parameter term from the excursion is $`-ct\tau p_i`$, using stationarity on the graph. At the matching point the variation of $`V_A-V_B`$ is

```math
J_c\delta\log(\xi_B/\xi_A)+R_B(C)-R_A(C).
```

Take the zero mode of the first formula for B and add: the logarithmic terms cancel after including $`J_c\log\zeta`$. The zero modes of the R's also cancel. The remaining nonzero modes of $`R_i/(ct\tau)`$ tend to $`-[p_i]_+`$. Indeed for a positive mode j the equation reads
$`[R_i]_j=l_i^j[R_{i'}]_j-ct\tau[p_i]_j`$; solve in two steps. For a negative mode solve after transporting backwards, again with factors $`l_i^{|j|}`$. This works as germs, and the resulting estimates extend in the absolutely convergent chart norms of [M, §3], on smaller domains containing the evaluations, also for derivatives on a smaller Z disk.

Thus the limit is

```math
-[p_B]_0+[p_A]_+(C)-[p_B]_+(C)
            =G+[p]_+(v_+)+[p]_-(v_-).
```

Indeed the transposed polynomial on B is $`-p`$ with the Laurent orientation inverted. Since $`p(v_+)=-p(v_-)`$ by (6), the expression is $`-Q`$.

Equality of the ratios therefore gives $`\partial_Z Q=0`$ on the chosen mean pair. Along the sheet toward $`Z=0`$ the last displayed expression tends to zero: it is
$`[p]_+(v_+)-[p]_+(v_-)+p(v_-)`$, and the coefficients of the positive part stay bounded, both arguments tend to zero and P is odd in $`w\to0`$. This proves (8). $`\square`$

### 5. One curve for all the outer sheets

We continue (8) algebraically. Write

```math
\gamma=x+y,\qquad \kappa=\frac{1+\mu}{1-\mu}>1,\qquad
             x=(\gamma-H)/2,\quad y=(\gamma+H)/2.
```

Our identity thus far is on $`\gamma=-\kappa H`$. Scale $`u,v,w`$ by a common factor, $`b'`$ by its square, the means by its $`\nu`$-th power and Z by its $`(\nu+1)`$-st power. Then Q scales by the N-th power. Work first with $`u=1,\ b'=z`$, allowing z to vary, which is legitimate since $`t_1\ne0`$ at the starting scale. The matching equations for the phases are independent of $`\gamma`$, because

```math
\begin{split}
  X+Y&=\gamma+U(v),\qquad U(v)=T(z/v)-T(v),\\
  U(v)^2&=D_0(W)=(W^\nu-H)^2-4T(v)T(z/v).
 \end{split}                                                       \tag{9}
```

Here U is a new symbol for the nonconstant part, and $`D_0`$ is a polynomial in W and z: the last product is symmetric in $`v,z/v`$, with $`v+z/v=W-1`$. Given $`W(v_\pm)=\pm w`$, the two equalities of actions in (6) are together equivalent to $`U(v_+)=U(v_-)`$. In particular $`s=w^2`$ is a root of

```math
E(s,z)=\frac{D_0(w)-D_0(-w)}{2w}.
```

**Lemma 3.** All these nonzero w branches lead to the following patch. At a simple negative zero $`z_0`$ of $`H(z)`$ with $`t_1(z_0)>0`$, take the root with $`w^2`$ tending to infinity. For $`v_+`$ the large inverse at $`w`$, $`v_-`$ the small inverse at $`-w`$, (8) holds near this point for **both** $`\gamma=-\kappa H`$ and $`\gamma=\kappa H`$.

**Proof.** Put $`k=(\nu-1)/2`$. The degree of E in s is k with leading coefficient $`-2H`$, since $`T(v)T(z/v)`$ has W-degree at most $`\nu-1`$. At $`z=0`$ one has $`E=-2s^k`$. The constant coefficient in s is exactly of order one in z: to first order at $`z=0`$,

```math
T(v)T(z/v)=\nu z\,\frac{W^\nu-1}{W-1}+O(z^2).
```

One can use the large inverse for generic W to check this polynomial identity. The coefficient of W is $`\nu z+O(z^2)`$, since $`\nu\ge3`$. Consequently E is irreducible over $`\mathbb C(z)`$ by Eisenstein at z.

Take $`z_0`$ as in [T, Lemma 2], the largest negative zero of $`H(z)`$; existence, simplicity and $`t_1(z_0)>0`$ follow there from the Legendre formula. At infinity in W,

```math
T(v)T(z/v)= zt_1 W^{\nu-1}+
                    (zt_1+z^2t_2) W^{\nu-2}+O(W^{\nu-3}),
```

by $`v=W-1+O(1/W)`$, $`t_\nu=1,\ t_{\nu-1}=\nu`$. At $`z=z_0`$ use

```math
(\nu+2) z^2 t_2=\nu zH-Z,\quad Z=zt_1
```

from the first Laurent mode of the derivative of $`W^\nu`$. Thus the coefficient of $`s^{k-1}`$ in E is nonzero at $`z_0`$. On the curve, $`s=\infty`$ is a simple pole there, by the implicit equation in $`1/s`$. More precisely

```math
H w^2\longrightarrow L=-2\frac{\nu+1}{\nu+2}Z_0>0,\qquad
                         Z_0=z_0t_1(z_0)<0 .                      \tag{10}
```

Irreducibility allows continuation from the initial root to this one (delete finitely many singular and branch values; the covering of simple roots is transitive, since otherwise a product over a proper orbit has single-valued meromorphic, hence rational coefficients). The inverse choices and w are algebraic, so continue them along the path avoiding their exceptional values as well. The two choices of the sign of w give the same assertion after relabeling by a turn about $`z_0`$, because the pole is simple. Near the pole, one inverse must be large, the other small: with both large or both small the leading terms of U have opposite signs. If the large inverse is at $`-w`$, interchange the two indices and rename w by $`-w`$ **in the matching**. To see that the resulting test still vanishes, its expression is $`G+[p]_+(v_+)+[p]_-(v_-)=-Q`$ by the pointwise oddness already used in Lemma 2. This proves the assertion for $`\gamma=-\kappa H`$, with $`v_+`$ large and with both signs of w by the turn about the pole. The large and small inverses are single-valued at infinity as functions of $`1/w`$, with the large inverse meromorphic.

Finally at the opposite sign of w the two phase variables are $`z/v_-,z/v_+`$. The constant part H is unchanged. Replacing $`\gamma`$ by $`-\gamma`$ and v by $`z/v`$ negates $`\gamma+U(v)`$ but leaves W unchanged. Since P is odd in W and weighted homogeneous, its $`\Gamma`$-powers all have the same parity. Hence this substitution merely multiplies p by a common sign while exchanging its positive and negative Laurent parts. This proves (8) on the second ray as well. $`\square`$

Use $`(H,Z)`$ near $`(0,Z_0)`$ as coordinates after returning to variable u close to one: the Jacobian is nonsingular by the simple zero and the two scaling powers. Homogeneity and (10) show that the identity holds near this patch on the two rays, including at real $`H>0`$ small, with w real large and positive. In particular

```math
w^2=\frac{L(Z)}H+O(1),\qquad L(Z_0)=L,\qquad L(Z)>0
```

with analytic coefficients. The matching phases on the selected sheet satisfy

```math
\begin{gathered}
 v_+=w-u+O(1/w),\qquad v_-=O(1/w),\quad
 \omega_\pm=b'/v_\pm,\quad \omega_-=-w-u+O(1/w),\quad \omega_+=O(1/w),\\
                    \chi'=X(v_-)=Y(v_+)=\gamma/2+O(1/w).
                                                                    \tag{11}
 \end{gathered}
```

Here $`\chi'`$ is a target, unrelated to the sign condition in [M]. We will vary the means off the rays while keeping this target fixed.

### 6. A characteristic with two fixed ends

Hold the target $`\chi'`$ fixed, now varying $`x,y,Z`$ independently on the patch. Write

```math
\begin{aligned}
     R(\chi';x,y,Z)&=[p]_+(v_-),\qquad X(v_-)=\chi',\quad v_-\text{ small},\\
     L_-(\chi';x,y,Z)&=[p]_-(v_+),\qquad Y(v_+)=\chi',\quad
                       \omega_+=b'/v_+\text{ small}.
 \end{aligned}
```

These functions are regular near the limiting point since $`t_1\ne0`$. Off the matching we put $`Q=G+R+L_-`$, with $`W_\pm=W(v_\pm)`$. The equations of [T, Lemma 3] read

```math
\begin{aligned}
 R_x&=-\omega_-R_Z-G_x, & R_y&=v_-(R_Z+G_Z),\\
 (L_-)_x&=-\omega_+((L_-)_Z+G_Z),\qquad & (L_-)_y&=v_+(L_-)_Z-G_y,\\
 (\partial_x+\omega_\pm\partial_Z)W_\pm&=0,\qquad&
 (\partial_y-v_\pm\partial_Z)W_\pm&=0 .
 \end{aligned}                                                       \tag{12}
```

The last line uses the unprojected calculation there at fixed X or Y. To check the specialization, take $`M=1`$ in the graph relation $`Y=X+W^\nu`$, with conjugate $`-W`$ at X. The normalized Laurent variable of [T] is $`-t_1v`$; its opposite variable is $`t_1 b'/v`$. The coefficients B, C, D in that calculation are $`-1/t_1,-Z,-t_1^2 b'`$, respectively. Thus $`Z/(-t_1v)=-\omega,\ B(-t_1v)=v`$, and similarly $`Z/(t_1\omega)=v,\ (Z/D)t_1\omega=-\omega`$. The equations only need these nonsingular changes and p a fixed polynomial in X and W, equivalently in Y and W. They do not require unequal slopes.

Put

```math
\begin{gathered}
       \Delta v=v_+-v_-,\qquad \Delta\omega=\omega_+-\omega_-,\\
       \mathcal X=\Delta v\,\partial_x+\Delta\omega\,\partial_y+
                 (\Delta v\,\omega_--\Delta\omega\,v_-)\partial_Z .
 \end{gathered}
```

The last coefficient is also $`\Delta v\,\omega_+-\Delta\omega\,v_+`$. By (12) this field annihilates both $`W_\pm`$. Starting at matching it therefore preserves $`W_\pm=\pm w`$ at the original w; the remaining equation $`X(v_+)=Y(v_-)`$ holds since both equal $`\chi'-w^\nu`$. Moreover (12) gives exactly

```math
\mathcal X Q=-\Delta v\,\Delta\omega\,G_Z .    \tag{13}
```

Indeed only $`\Delta\omega\,v_-G_Z`$ from R and $`-\Delta v\,\omega_+ G_Z`$ from $`L_-`$ remain besides the field's Z term on G, after the mean derivatives cancel. We also have $`\mathcal X\gamma=\Delta v+\Delta\omega=2w`$.

Take an initial point $`\gamma=0,\ H=\delta>0,\ Z=Z_0`$ at the positive w of (11), and hold its target fixed. Here $`w^2\delta=L+O(\delta)`$. With dot denoting $`\mathcal X/(2w)`$, (11) and (13) give

```math
\dot H=u/w+O(w^{-2}),\qquad \dot Z=-w/2+O(1),\qquad
           \dot Q=-\tfrac w2(1+O(w^{-2}))G_Z .                      \tag{14}
```

The estimates hold uniformly for $`|\gamma|\le 2\kappa\delta`$. In fact up to a first exit from $`\delta/2\le H\le2\delta`$ and Z near $`Z_0`$, they give $`H=\delta+O(\delta/w),\ Z=Z_0+O(1/w)`$, excluding such an exit. The target inverses remain on their small branches, as W remains fixed at each end and $`b'`$ stays away from zero. The simple pole branch in (10) is the only one there with w large and positive. Also $`u=1+O(1/w)`$.

Now $`r=\gamma/H`$ is increasing and its range includes $`[-\kappa,\kappa]`$. On this interval we have

```math
\begin{gathered}
 H=\delta(1+r/w+O(w^{-2})),\qquad Z=Z_0-Lr/(2w)+O(w^{-2}),\\
                 \frac{d\gamma}{dr}=\delta(1+2r/w+O(w^{-2})).        \tag{15}
 \end{gathered}
```

Indeed use $`\dot H=1/w+O(w^{-2})`$ and $`d\gamma/dr=H/(1-r\dot H)`$. We have reached points where Q vanishes at **both** ends by Lemma 3. This uses neither equality at intervening means nor any assumption about the sign of an extremum.

### 7. Two moments of the source

We show $`G_Z`$ vanishes identically near the node. By [M, (22)] or [T, (17)] the constant mode satisfies

```math
G_{xy}=-\partial_Z(b'G_Z).
```

Suppose $`G_Z`$ has first ordinary degree j in the means at the node, with coefficients analytic for Z near $`Z_0`$. Its first homogeneous term has zero mixed derivative, by differentiating the equation once in Z. Under $`(x,y)\mapsto(-y,-x)`$ the function has fixed parity, by the Laurent inversion used in Lemma 3. By scaling each coefficient at this degree has the same dependence on Z. Thus

```math
G_Z=\beta (Z/Z_0)^{a-1}(y^j\pm x^j)+
                     O((|x|+|y|)^{j+1}),\qquad
           a=\frac{N-\nu j}{\nu+1},\quad \beta\ne0,                \tag{16}
```

using the plus sign if $`j=0`$. In particular the leading coefficient cannot happen to vanish at $`Z_0`$.

Integrate the last equation of (14) between the two ends, substitute (15) and (16) with $`x=(r-1)H/2,\ y=(r+1)H/2`$, and divide by $`-w\delta^{j+1}\beta/2`$. Since $`\delta=O(w^{-2})`$, we obtain

```math
\begin{aligned}
 0&=\int_{-\kappa}^{\kappa}
       \left[\left(\frac{r+1}2\right)^j\pm
             \left(\frac{r-1}2\right)^j\right](1+C r/w)\,dr+O(w^{-2}),\\
 C&=j+2-(a-1)\frac{L}{2Z_0}
                  =\frac{2j+\nu+3+N}{\nu+2}>0 .                   \tag{17}
 \end{aligned}
```

The bracket is strictly positive for $`r>0`$. If even, its integral is positive; if odd, its integral against r is positive. In either case (17) is impossible as $`w\to\infty`$.

Consequently $`G_Z=0`$ and $`G_{xy}=0`$. By homogeneity and analyticity at zero means this gives either zero G, or
$`G=b_1x^i+b_2y^i`$ with $`N=\nu i`$. This identity is polynomial in $`u,b',\gamma`$ and so holds also at $`b'=0`$. There $`G=P(\gamma,u),\ H=u^\nu`$. The case of zero G is impossible. In the other case oddness in u forces $`b_1=-b_2`$, but a nonzero such difference has a nonzero $`\gamma^{i-1}u^\nu`$ term. This contradicts the gauge normalization of §4.

We have proved formal agreement up to the permitted changes. Convergence of the gauge and transport of the conjugacy follow exactly as at the end of [M, §8]: on a regular ray $`I=-s_0^\nu,\ J=-d_0s_0^\nu`$ with $`0<d_0\ne1`$, the difference of the two projected first derivatives is analytic in $`s_0`$ by the simple scaled root, and recovers the formal gauge derivative at $`-s_0^\nu`$ to all orders. Hence the gauge converges; equality of Taylor series on the nonsingular graphs gives actual equality. Transport on the q-return chart and along the excursion proves the theorem. $`\square`$
