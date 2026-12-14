# The short wait at a tangent connection of unequal slopes

## A one-list inverse test and a boundary equation for the two halves of a Laurent polynomial

*Candidate proof, not externally peer reviewed.*

### 1. The data

In a bounded planar strictly convex billiard with regular real analytic boundary, let $`L_{P,Q}`$ be the greatest perimeter for winding P in Q steps, using increments in $`[0,1]`$ in a positive period-one boundary parameter. Write $`\beta(P/Q)=-L_{P,Q}/Q`$, with its continuous convex extension. Fix a reduced $`v=p/q`$ in $`(0,1)`$. Use

```math
0<b<q,\quad pb\equiv-1\bmod q,\quad h=(1+pb)/q,\quad
 P=pn+h,\quad Q=qn+b.
```

Our only observations are

```math
L_{(m+1)P-p,\ (m+1)Q-q}.                         \tag{1}
```

Use any unbounded set of positive integers n and, at each of them, any unbounded set of positive integers m. These are right Farey neighbors of right Farey neighbors. In comparisons, differences $`O_{n,C}(e^{-Cm})`$ for every $`C>0`$ are allowed.

Assume a unique maximizing periodic orbit at v up to cycling, hyperbolic, and a unique increasing minimizing connection modulo lift and time. More precisely, index the lifted periodic sites in increasing order by $`a_i`$, with $`a_{i+q}=a_i+1`$. Between the asymptotic phases

```math
z_{iq+j}-ip\ \longrightarrow\
 \begin{cases}
   a_{jp}&i\to-\infty,\\
   a_{1+jp}&i\to+\infty,
 \end{cases}\qquad 0\le j<q ,
```

require a unique minimizer of the excess negative chord length, subtracting $`q\beta(v)`$ per q edges, up to translation by whole blocks with the corresponding lift correction. Other gaps are equivalent by shifts.

**Theorem.** In this class, for connections tangent with unequal slopes as in (2), the observations (1) determine the analytic symplectic germ of the collision dynamics along the periodic and connecting orbits up to overall reversal. That is, on neighborhoods of the corresponding compact sets one obtains a symplectic analytic conjugacy, or an anti-symplectic analytic conjugacy to the inverse.

There is no restriction on nonlinear terms of the saddle normal form. In particular the proof works also for an exactly linear normal form, if realized. We assert neither determination by a single level of lengths nor global rigidity of the table. We make no claim here about the equal-slope tangency.

We use the following companion manuscripts, by title:

* [O] *The one short wait inside a double Farey test*, §§2–6, for uniform localization and the short-interval observable. Its theorem concerns a transverse connection. We will work instead in unprojected graph coordinates.
* [R] *Two regular rays at a tangent billiard connection*, §§2–3, 6, 8 for the one-excursion observables, angular equations and final gauge argument. Its inputs include [F] *A single Farey sequence and the local normal form of a convex billiard*, Theorem 1, and [C] *Recovering a whole chain of saddle connections from maximal marked lengths*, §8.

The angle in the central observation alone gives a constant term. The short wait gives the two **nonconstant** halves evaluated at different roots. We continue both evaluations to small roots at the same node. There the first possible homogeneous contribution cancels. Its effect one degree later has a fixed sign.

### 2. Scaled graph and measured quantities

Take the local $`q`$-step chart and the excursion from time $`-Rq`$ to $`Rq+b`$ for a common sufficiently large R, as in [R, §2]. Write

```math
\begin{gathered}
 (X_0,Y_0)\mapsto (X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\qquad I=X_0Y_0,
 \qquad \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\\
 (I/w,w)\mapsto(u',J/u'),\qquad
 r=\log w,\quad s=\log(-u'),\qquad dS=r\,dI+s\,dJ .
 \end{gathered}
```

Normalize $`S=0`$ at the connection, where $`I=J=0,\ r=r_*,\ s=s_*`$; let $`a=-\exp(r_*+s_*)<0`$. At tangency $`I,s`$ are regular coordinates, $`K=S-Js`$ is analytic, and

```math
\begin{aligned}
 K_I=r&=r_*-M(s-s_*)+O(|I|+(s-s_*)^2),\\
 -K_s=J&=MI+c^{-\nu}(s-s_*)^\nu+
 O(I^2+|I(s-s_*)|+|s-s_*|^{\nu+1}),
        \qquad c,M>0,\quad \nu\ge3\text{ odd}.                        \tag{2}
 \end{aligned}
```

Unequal slopes means $`M\ne1`$. By reversing as in [R, §2] we may assume $`0<M<1`$. The switch interchanges the logs and the actions and sends M to its reciprocal. Every wait word used below is cyclically equivalent to its reverse, so the switch preserves the local stationary costs and central exponent functions used in the proof.

Put

```math
k=n-2R,\quad t=\mu^k,\quad \tau=t^{1/\nu},\quad \rho=kt,\qquad
 I=tX,\ J=tY,\quad r-r_*=c\tau U,\quad s-s_*=c\tau W.
```

Use $`\tau,\rho`$ as independent small parameters for analytic equations. On bounded sets

```math
Y=MX+W^\nu+O(\tau W^{\nu+1}+\tau XW+tX^2),
 \qquad U=-MW+O(\tau W^2+\tau^{\nu-1}X).                             \tag{3}
```

Here and below bounds written as sums of signed monomials refer to the corresponding analytic ideals. A transfer across $`k+e`$ local returns matches $`Y=X'`$ and

```math
\begin{aligned}
 V_e(Y)&=c\tau(W+U'),\\
 V_e(y)&=\log(y/a)+e\ell+(\rho/t+e)(\Phi(ty)-\ell).                 \tag{4}
 \end{aligned}
```

The apparent singularity at $`t=0`$ is removable. Its action is

```math
\mathcal A_e=ty(\log(-y)-1+e\ell)
           +(\rho/t+e)\int_0^{ty}(\Phi(I)-\ell)\,dI-S,\qquad y=Y ,
```

with S taken on the initial graph. Its differential in the state variables is terminal minus initial for $`\alpha=t r\,dX`$, whose exterior derivative is minus the area $`ct\tau\,dX\wedge dU`$. The centered negative length

```math
-L_{DP-p,DQ-q}-(DQ-q)\beta(v)-D\beta'_+(v)/q,\qquad D=m+1
```

is the sum of these actions. Indeed the primitive calculation of [R, (5)] applies to any number of cuts with the same constants per cut and per q-return. By [O, §2], uniformly in m, every maximizer for (1) has m ordinary transfers $`e=0`$ and one short transfer $`e=-1`$, near the given connecting and periodic orbits. The proof there uses only the two uniqueness assumptions and hyperbolicity. In particular (4) first gives $`tY\sim t a\mu^e`$ for the matched actions (they are exponentially small by the unscaled equation), and (2) bounds the scaled W.

From (1) we know the central lengths $`L_{P,Q}`$ by continuity. Applying [F] to these lengths gives $`\Phi`$. By [R, §2], applied only to its one-excursion centers, we know $`a,\nu,M,c`$: the centered cost is

```math
D_0=-L_{P,Q}-Q\beta(v)-\beta'_+(v)/q
      =-ta-t\tau L(a,a)+o(t\tau),\qquad
 L(x,y)=\frac{c\nu}{\nu+1}(y-Mx)^{1+1/\nu}
```

with the real odd root. The central orbit is unique and hyperbolic for large n. Applying [F] to (1) at each such retained n gives the whole central exponent function $`\phi`$ in canonical product $`J_c`$; the trace is asymptotic to $`1/(\tau aL_{xy}(a,a))`$, and
$`-(\nu+1)L(a,a)/(\nu^2 a^2 L_{xy}(a,a))=(1-M)^2/M`$.
These calculations need only $`(1-M)a\ne0`$, not $`M\ne\mu`$. Match the two logs by a constant gauge. Write

```math
J_c=ct\tau Z,\qquad
 \mathcal W=D_0+\int_0^{J_c}\phi(j)\,dj,\quad
 \lambda=e^{-\phi(J_c)},\qquad N_0=\mathcal W-J_c\phi(J_c).          \tag{5}
```

All are known as germs for the retained n.

### 3. A normal chart reaching both ends of the short transfer

Let $`Z=\xi\eta`$; in a power series in $`\xi,\eta`$, brackets $`[\,]_i`$ select exponent difference i and $`[\,]_\pm`$ select all strictly positive or negative modes. Put $`\partial=\xi\partial_\xi-\eta\partial_\eta`$.

**Lemma 1.** For every fixed sufficiently large A one can take a chart of area $`ct\tau\,d\xi\wedge d\eta`$, analytic in the parameters through zero on

```math
|\xi|,|\eta|< A,\qquad |Z|<\delta
```

for some $`\delta>0`$, normalizing the ordinary transfer to

```math
\mathcal N:(\xi,\eta)\longmapsto(l\xi,\eta/l),
                 \qquad l=\tau\Lambda(Z)=\lambda(Z).
```

The equality with (5) refers to physical parameters. Transfer compatibility holds in particular for ordinary steps with initial $`\xi`$ and terminal $`\eta'`$ of modulus at most $`A/2`$, matching with $`Z=l(Z)\xi\eta'`$ near zero. At zero parameters, with $`H=(1-M)a`$, one has

```math
\begin{aligned}
   W&=u+B\xi-\eta/M,\qquad U=-MW,\\
   [W^\nu]_0&=H,\qquad [W^\nu]_1=-M\xi,\qquad \Lambda=ca B,\\
   X&=a-[W^\nu]_+/M,\qquad Y=a+[W^\nu]_- .                          \tag{6}
 \end{aligned}
```

Here $`u,B`$ are functions of Z with $`u(0)=H^{1/\nu}`$. The construction is uniform under compact analytic interpolations of K preserving (2)'s displayed terms.

**Proof.** This is the unprojected version of [O, Lemma 1]. On the power series use the norm

```math
\sum_{i,j\ge0}|f_{ij}|(1+|i-j|)A^{|i-j|}\delta^{\min(i,j)}
             \qquad(0<\delta<A^2).
```

It is submultiplicative; the zero-mode product $`[f\partial g]_0`$ is bounded bilinear. Fix $`[X]_1=\xi`$. Choose as unknowns the common zero mode of $`X,Y`$, the modes $`[X]_{\ge2},[Y]_-`$, the whole W and $`\Lambda(Z)`$. Set

```math
[Y]_j=l^j[X]_j,\qquad [X]_{-j}=l^j[Y]_{-j}\quad(j\ge1).
```

Impose the graph equation for Y in (3), evaluating U by (3), and use

```math
\begin{aligned}
 [V_0(Y)-c\tau W]_j&=l^j[c\tau U]_j &&(j\ge0),\\
 [V_0(X)-c\tau U]_{-j}&=l^j[c\tau W]_{-j} &&(j\ge2),\\
 [U\partial X]_0&=Z .                                               \tag{7}
 \end{aligned}
```

Divide the first two lines by $`\tau`$ except in mode zero. For the needed logarithm of Y first use $`(\xi,\eta)\mapsto(\xi/\epsilon,\epsilon\eta)`$ with $`\epsilon>0`$ fixed small. The negative modes shrink by $`\epsilon^j`$ and the positive modes have factors $`(l/\epsilon)^j`$, so the logarithm now converges in norm near the limiting solution; project and multiply by $`\epsilon^j`$ for nonnegative modes. Use opposite dilations for X. This proves analyticity of the required expressions, not of arbitrary individual logarithms over the whole region. All divided numerators vanish identically at $`\tau=0`$ before division.

At zero parameters the mean is a, the high equations $`|j|\ge2`$ fix those modes of W to zero, and the area equation then yields $`-M\xi[W]_{-1}=Z`$. The mean and positive first mode of (3) give the middle line of (6), except for $`\Lambda`$, which follows from the positive first mode of (7). The remaining X and Y modes follow linearly. These operations give also a bounded inverse to the linearization. Indeed after high W modes are solved, their variations in area are known and the other X modes drop out of its derivative; division by Z on zero modes vanishing at zero, and each fixed monomial shift on its image, are bounded. The two equations for $`u,B`$ have triangular derivative at $`Z=0`$ with diagonal $`\nu u(0)^{\nu-1}`$; its analytic matrix inverse acts boundedly for sufficiently small $`\delta`$. The analytic implicit function theorem applies, also uniformly on the stated compact sets.

To check the unused mode, work first as germs with $`\tau>0`$. The residual

```math
E=V_0(Y)-c\tau W-c\tau U\circ\mathcal N
```

has only mode $`-1`$ by (7) and $`Y=X\circ\mathcal N`$. Since $`dX\wedge dU=-dY\wedge dW`$,

```math
dY\wedge dE=c\tau(dX\wedge dU-\mathcal N^*(dX\wedge dU)).
```

The Jacobian on the right has zero constant mode since $`\mathcal N`$ preserves area and Z. That on the left has constant mode $`\partial_Z[E\partial Y]_0`$ by monomials. Thus $`[E\partial Y]_0=0`$, forcing $`E=0`$ since $`[Y]_1=l\xi\ne0`$. Now the Jacobian of $`X,U`$ is invariant, hence has no nonzero modes since $`0<l(0)<1`$; (7) gives its constant mode one. This identifies the normal form, using the canonical area scale in (5). For the continued steps the equation in the statement gives $`Z=O(\tau)`$, the matched variable stays near a, and both identities extend analytically in $`\xi,\eta'`$. Area extends as well. Local immersions suffice here; no assertion of global injectivity on the displayed region is needed. $`\square`$

### 4. Singular endpoint and recovery of a second reading

Write $`a'=a/\mu`$. For the short transfer take the initial and terminal normal coordinates

```math
A_-=(p_0 c_+,c_-),\qquad A_+=(c_+,p_0 c_-),\qquad
         Z=p_0 c_+c_-.
```

Here $`p_0`$ is an auxiliary small real variable unrelated to p. The two equations are

```math
Y(A_-)=X(A_+)=w,\qquad V_{-1}(w)=c\tau(W(A_-)+U(A_+)).          \tag{8}
```

At $`\tau=\rho=p_0=0`$ this prescribes $`w=a'`$, with

```math
W(A_-)=w_-=(a'-Ma)^{1/\nu}<0,\qquad
 W(A_+)=w_+=(a-Ma')^{1/\nu}.
```

Choose A in Lemma 1 large enough to contain both limiting points well inside half its radius. By (6), the axis coordinates determine the corresponding W's by affine maps with nonzero slopes. Both $`c_\pm`$ are nonzero since $`a'\ne a`$. If $`M\ne\mu`$ both roots are simple, so (8) has an analytic solution through zero.

**Resonant case $`M=\mu`$.** Put $`b_0=W(A_+)`$ temporarily and use it instead of $`c_+`$, which is possible near this point. With $`p_0`$ independent and $`w=X(A_+)`$ replaced by an extra unknown, first solve the Y and log equations for $`c_-,w`$, using $`w_-\ne0`$. The residual for $`X(A_+)=w`$ can be taken as

```math
\mathcal F=Y(A_+)-Mw-(Y-MX)(A_+)=M(X(A_+)-w).
```

At $`\tau=\rho=p_0=0`$ it equals $`-b_0^\nu`$ identically. At $`b_0=0`$ its $`p_0`$-derivative there is nonzero: w remains $`a'`$, and $`Y(A_+)=a+[W^\nu]_-(A_+)`$ in (6) has nonzero first derivative since $`c_-\ne0`$ and $`[W^\nu]_{-1}/\eta=-\nu H^{(\nu-1)/\nu}/M`$ at $`Z=0`$. So the solution is a regular graph $`p_0=p_0(b_0,\tau,\rho)`$.

At $`p_0=0`$ its physical real root satisfies

```math
b_0^\nu=c a\big(-M H^{1/\nu}-w_-\big)\tau+o(\tau),               \tag{9}
```

with strictly negative coefficient. Indeed $`w=a'+c\tau a'w_-+o(\tau)`$ by (8); the ordinary step from $`A_+`$ ends near the center on the axis, so
$`Y(A_+)=a-c\tau a M H^{1/\nu}+o(\tau)`$ by (4). Use (3), with $`\rho=o(\tau)`$. More precisely these expansions of $`\mathcal F+b_0^\nu`$ at $`p_0=0`$ hold as $`b_0\to0`$ independently. Thus the root exists, is unique among nearby real roots and is simple for small positive $`\tau`$, by rescaling by $`\tau^{1/\nu}`$. Moreover it continues in a fixed one-sided interval of $`p_0`$ from zero out towards more negative $`b_0`$. In fact $`p_0(b_0,0,0)`$ starts with a nonzero multiple of $`b_0^\nu`$; for $`|b_0|`$ at least a small fixed multiple of $`\tau^{1/\nu}`$ its derivative has unchanged sign locally, since the derivative error is $`O(\tau+|\rho|)`$. This argument is uniform under the interpolations of Lemma 1. At every fixed small nonzero $`p_0`$ on that side the limiting solution is simple and common to all interpolants. At fixed physical parameters (8) is analytic on a germ at zero as well.

**Identification of the short action.** On the normal chart choose a primitive $`U_0`$ with

```math
\alpha=ct\tau\eta\,d\xi+dU_0 .
```

Subtract terminal minus initial $`U_0`$ from each action. For the ordinary step the result is $`N_0`$ of (5), by its differential $`J_c\,d\log\lambda`$ at fixed parameters and its central value. Let $`\mathcal L(p_0)`$ be the corrected short action on (8). We claim this germ at zero is known for each retained large n.

Indeed closing by m ordinary steps gives

```math
p_0=\lambda(p_0 c_+c_-)^m,\qquad
      \text{total cost}=\mathcal L(p_0)+mN_0(p_0c_+c_-).              \tag{10}
```

We justify that this is the measured word, including at resonance. For each large n and all sufficiently large m the solution near zero gives a real stationary word by the transfer equations of Lemma 1. We check uniqueness in the boxes forced by localization. For any such word, X is near a except at the short match near $`a'`$; (3) fixes the limiting W's to $`H^{1/\nu}`$ on ordinary interior excursions and $`w_\pm`$ on the two ends. All roots except possibly $`w_+`$ are nonzero. With indices running around the word, first solve the log equations for the X's as functions of neighboring W's; these functions vary in W with derivatives $`O(\tau)`$ uniformly, by (3)–(4). In the graph equations for the remaining W's, leaving out $`W(A_+)`$, solve the simple powers on the indicated branches, moving all errors to the right. The resulting simultaneous substitution contracts in supremum norm with factor $`O(\tau)`$, since each equation uses only boundedly many neighbors and all errors have bounded derivatives after removing $`\tau`$. This gives unique solutions in the fixed small boxes and bounded derivatives in the omitted variable, independent of m. If $`w_+\ne0`$ solve all at once. If $`w_+=0`$, for $`m\ge2`$ the successor of $`A_+`$ has ordinary limiting root $`H^{1/\nu}`$. Thus the omitted equation has (9) with the same uniform expansion and derivative of the error $`O(\tau)`$. It too has just one real solution there. Consequently every maximizing word agrees, up to cycling, with (10).

Now use [O, Lemma 2]: with $`v_m=\lambda(0)^m`$ the solution is $`p_0=v_m T(v_m,mv_m)`$, T analytic with $`T(v',0)=1`$. This follows by writing

```math
T=\exp\!\left\{(mv_m)T\,\frac{\log(\lambda(p_0 c_+c_-)/\lambda(0))}{p_0}\right\}.
```

The cost minus $`mD_0`$ is analytic in the same two variables. Its first differing total degree would contribute $`v_m^j`$ times a nonzero polynomial in m, contrary to (1)'s precision. Setting the second variable to zero gives $`\mathcal L`$. This proves the claim. At resonance equality of these germs continues to every fixed sufficiently small $`p_0`$ on the common side described after (9), even if that side is not where the physical words close. Reversing preserves the measured actions by reversing the local cyclic words as in §2.

### 5. Laurent observations of the first discrepancy

As in [R, §8], gauge the graphs to successive finite orders by
$`(X_0,Y_0)\mapsto(e^{-g(I)}X_0,e^{g(I)}Y_0)`$.
At weights $`\nu j`$, $`j\ge2`$, for weights $`\nu,1`$ on $`I,s-s_*`$, remove the pure $`(s-s_*)^{\nu j}`$ term in K. Indeed the leading gauge direction in the scaled arguments $`X,W`$ is a multiple of

```math
(MX+W^\nu)^j-X^j .
```

At fixed I,J the variation of S is the integral of the log shift in I minus that in J; at fixed $`I,s`$ this is the variation of K. This proves the direction formula also before projection. A finite gauge need only be used to the order under consideration.

Suppose there is a first difference

```math
\dot K(tX,s_*+c\tau W)=\tau^N P_*(X,W)+O(\tau^{N+1}),
                          \qquad N>\nu+1 ,
```

where the dot denotes differentiation along linear interpolation. The nonzero polynomial $`P_*`$ has weight N. A variation argument gives two tests on the limiting chart (6). With $`p_*=P_*(X,W)`$ there, they are

```math
[p_*]_0=0,\qquad [p_*]_-(A_-)+[p_*]_+(A_+)=0 .               \tag{11}
```

Use the limiting (8) for small $`p_0`$, on the one side from §4 if necessary.

Here are details to keep track of the singular projection. For interpolation parameter $`\gamma`$, on the full chart write $`\alpha=ct\tau\eta\,d\xi+dU_0+E_0\,d\gamma`$. Along the transfer the differential of the corrected action has the extra term

```math
(E_0(\mathrm{end})-E_0(\mathrm{start})-f(\mathrm{start}))d\gamma,
                \qquad f=\dot K(tX,s_*+c\tau W).
```

This follows directly from $`S=K+Js`$, since the $`ds`$ terms cancel, whether or not $`I,J`$ are regular coordinates. On the ordinary step the change in multiplier gives $`J_c\partial_\gamma\log l`$ in the endpoint forms, also present in the derivative of $`N_0`$. Thus as in [O, (13)–(14)],

```math
\begin{aligned}
   \partial_\gamma\mathcal W&=-[f]_0,&
    [E_0]_i&=[f]_i/(l^i-1)\quad(i\ne0),\\
   \partial_\gamma\mathcal L&=E_0(A_+)-E_0(A_-)-f(A_-).
 \end{aligned}
```

In the latter equation both endpoint forms cancel at fixed $`p_0`$; the zero modes of $`E_0`$ cancel too. The other modes together are $`-[f]_++O(\tau^{N+1})`$ in the norm of Lemma 1 since the errors have factors $`l^{|i|}/(1-l^{|i|})`$. Divide by $`\tau^N`$ and integrate over the interpolation. For the first reading use coefficientwise limits, for the second fixed small nonzero $`p_0`$ with common limiting endpoints. Equality of the two observables gives (11), since the first reading cancels the zero mode at the second. No common convergence radius of the physical return normal forms is assumed in this step.

For the algebraic argument allow two independent means $`x,y`$, setting

```math
\begin{gathered}
 H=y-Mx,\qquad W=u+Bv+C/v,\quad C=-Z/M,\quad
     {\rm ct}\,W^\nu=H,\qquad [v]W^\nu=-M,\\
 X=x-[W^\nu]_+/M,\qquad Y=y+[W^\nu]_-,\qquad U=-MW ,\\
 p_*=P_*(X,W),\qquad G(x,y,Z)={\rm ct}\,p_* .                       \tag{12}
 \end{gathered}
```

Here $`v`$ is now a Laurent variable, $`[v]`$ extracts its coefficient and $`{\rm ct}`$ the constant. Put $`b'=BC`$. The equations for $`u,b'`$ equivalently use $`H={\rm ct}\,W^\nu,\ Z=C[v]W^\nu`$. The normalization in v fixes $`[v]X=1`$. At $`x=y=a`$ this is exactly (6) with $`\xi=v,\eta=Z/v`$. In that case the second test reads the negative powers where $`Y=a'`$ and the positive powers where $`X=a'`$, evaluated on the two branches specified above. In particular Z varies over an interval ending at zero: $`Z/p_0=c_+c_-`$ tends to a nonzero number.

### 6. Continuing both ends to small roots

Define the polynomials

```math
(1+w+z/w)^\nu=h_0(z)+T_z(w)+T_z(z/w),\qquad
                  T_z(w)=\sum_{j=1}^{\nu} t_j(z)w^j .
```

Let $`z=b'/u^2`$. Then $`H=u^\nu h_0(z)`$, $`Z=u^{\nu+1}z t_1(z)`$. For $`x=y`$ set

```math
V_z(w)=P_*\!\left(\frac{h_0(z)}{1-M}-\frac{T_z(w)}M,\ 1+w+z/w\right),
 \quad R_z(w)=[V_z(w)]_+,\qquad L_z(w)=[V_z(z/w)]_+ .
```

Indeed $`p_*=u^N V_z(Bv/u)`$. On the short ends write $`\alpha_*=C/(u v_-),\ \beta_*=Bv_+/u`$. Since $`X`$ and $`Y`$ at their respective evaluations are $`x/\mu`$, (11) becomes

```math
\begin{gathered}
 {\rm ct}\,V_z=0,\qquad L_z(\alpha_*)+R_z(\beta_*)=0,\\
 T_z(\alpha_*)=\lambda_* h_0(z),\qquad
 T_z(\beta_*)=\sigma_* h_0(z),\qquad
 \lambda_*=\frac{\mu^{-1}-1}{1-M}>0,\quad
 \sigma_*=-M\lambda_*<0.                                           \tag{13}
 \end{gathered}
```

At $`z=0`$ the limiting roots are $`(1+\lambda_*)^{1/\nu}-1,(1+\sigma_*)^{1/\nu}-1`$ respectively, using real roots. The substitutions retain a nontrivial z interval since $`t_1(0)=\nu`$. In particular the constant-term identity is polynomial.

**Lemma 2.** Let $`z_0`$ be the largest negative root of $`h_0`$. At $`z=z_0`$ both right sides in (13) vanish. The second identity in (13) holds near $`z_0`$ on the two branches passing through **zero** there.

**Proof.** On $`z_0\le z\le0`$, $`h_0\ge0`$ and $`t_j>0`$ for $`j\ge1`$. Indeed for the ordinary Legendre polynomials one has, with $`t_0=h_0`$,

```math
t_j(z)=\frac{2^j\nu!}{(\nu+j)!}
   (1-4z)^{(\nu-j)/2}P_\nu^{(j)}(1/\sqrt{1-4z}).
```

This follows by differentiating the generating function
$`(1-2xs+s^2)^{-1/2}`$ j times in x and replacing s by $`\sqrt{1-4z}\,s`$; equivalently the coefficient of $`z^i`$ is $`\nu!/(i!(i+j)!(\nu-j-2i)!)`$. The roots of $`P_\nu`$ are simple and real in $`(-1,1)`$, by orthogonality; its largest root is positive and all its positive-order derivatives through order $`\nu`$ are strictly positive from there to 1 by the product formula. Hence $`\alpha_*`$ continues as a simple nonnegative real root all along the interval.

At $`z=z_0`$, zero is the **only** real root of $`T_z`$, and it is simple. To see this use

```math
w(w^2+w+z)T_z'(w)-\nu(w^2-z)T_z(w)
        =\nu h_0(z) w^2+(\nu+1) z t_1(z) w .                       \tag{14}
```

This is the projected logarithmic derivative identity for $`(1+w+z/w)^\nu`$, or follows by comparing coefficients. At a negative root the sign of $`T_z'`$ must therefore be negative to the left of the negative zero of $`w^2+w+z`$, and positive to its right. That zero itself cannot be a root. Since $`T_z`$ is negative near both $`-\infty`$ and $`0^-`$, neither kind of crossing is possible. Positive roots are already excluded.

We explain why no simplicity assumption along the second branch is needed. At $`z=0`$ the equation for $`\beta_*`$ has a single real root and all roots are simple unless $`\sigma_*=-1`$. In that case the equation is $`(1+w)^\nu=0`$ there, and

```math
\partial_z(T_z(w)+h_0(z))\big|_{(0,-1)}=\nu .
```

Thus near this point z is an analytic function of $`1+w`$ starting at exact odd order $`\nu`$. All roots are simple at nearby nonzero z, with exactly one real root on each side on the real line. The identity from either side continues on this analytic graph, so we may start just to the left of zero also in the resonant case.

Take a small simply connected complex neighborhood of the real interval on which the first branch is analytic. Off the finitely many discriminant points of the second equation, count its complex roots on which the second identity holds as a germ. This count is constant by continuation and permutation of the roots; the discriminant is not identically zero by the preceding paragraph. At ordinary real points nonreal such roots occur in conjugate pairs. Just left of zero the count is odd by (13) and uniqueness of the real root. Thus near $`z_0`$ at ordinary real points the identity still holds on some real root. By (14) and monicity that root must lie on the unique small branch there. This proves the lemma. $`\square`$

### 7. Equations with the target held fixed

We henceforth work near $`x=y=0,\ Z=-1`$ on the branch of (12) with $`z=z_0,\ u>0`$ at that point. Indeed $`h_0'(z_0)\ne0`$ and $`z_0 t_1(z_0)<0`$, so $`H,Z`$ are regular coordinates on the $`(u,z)`$ patch and $`B,C\ne0`$. For a small target $`\chi`$ define

```math
\begin{aligned}
 R(\chi;x,y,Z)&=[p_*]_+(v),\qquad X(v)=\chi,\quad v\text{ near }0,\\
 L_-(\chi;x,y,Z)&=[p_*]_-(v),\qquad Y(v)=\chi,\quad
                     w=D/v\text{ near }0,\qquad D=[v^{-1}]Y .
 \end{aligned}                                                       \tag{15}
```

In the second equation $`BD=Z`$ by (12); in particular both inversions are regular with first coefficients one. All these functions are analytic. By (13) and Lemma 2,

```math
G(x,x,Z)=0,\qquad R(x/\mu;x,x,Z)+L_-(x/\mu;x,x,Z)=0 .           \tag{16}
```

In fact the corresponding $`Bv/u,C/(uv)`$ on the two inverses go to zero. We used only polynomial identities and homogeneity to change the values of the means.

For $`G`$ we use [R, §6], specifically the identity

```math
G_{xy}=\tfrac M4\partial_Z(\sigma G_Z),
                             \qquad \sigma=-4b'.                     \tag{17}
```

The formula there applies to every polynomial in (12), not only one obeying two ray tests. We need a boundary equation in addition.

**Lemma 3.** With $`\chi`$ fixed and the two inverse variables v,w from (15),

```math
\begin{aligned}
 R_x&=(Z/v)R_Z-G_x,& R_y&= Bv(R_Z+G_Z),\\
 (L_-)_y&=(Z/w)(L_-)_Z-G_y,& (L_-)_x&=(Z/D)w((L_-)_Z+G_Z).
 \end{aligned}                                                       \tag{18}
```

Also, for $`X=x+v+A_2v^2+\cdots,\ Y=y+w+D_2 w^2+\cdots`$,

```math
(A_2-D_2)\big|_{x=y=0}=\frac{(1+M)u}{(\nu+2)Z}\ne0.        \tag{19}
```

**Proof.** Use $`\partial=v\partial_v`$ and $`\{f,g\}=\partial f\,g_Z-f_Z\,\partial g`$ at fixed means. Since $`Y=MX+W^\nu,\ U=-MW`$,
$`dX\wedge dU=-dY\wedge dW`$. The bracket $`\{X,U\}=-\{Y,W\}`$ has neither negative nor positive modes by the two representations, and its constant is one by the coefficients $`[v]X=1,\ [v^{-1}]U=Z`$. For $`i=x,y`$ write

```math
E_i=X_i U_Z-U_i X_Z=-Y_i W_Z+W_i Y_Z,\quad
 F_i=X_i\partial U-U_i\partial X=-Y_i\partial W+W_i\partial Y .
```

The two representations, using the same mode supports, give

```math
F_x=-Z/v,\qquad E_x=1/v+\text{constant in v},\qquad
 F_y=-Bv,\qquad E_y=-B_Z v .
```

For instance $`F_x`$ has no positive modes since $`Y_x`$ is strictly negative in modes; its constant vanishes since $`[v]X_x=0,\ [v^{-1}]U_x=0`$. For $`E_y`$ use $`X_y,X_Z`$ starting at mode two and the minus-Y expression for its top coefficient.

For any fixed polynomial f of $`X,U`$, $`f_i=E_i\partial f-F_i f_Z`$, by the unit bracket. On projecting this identity for $`p_*`$ to the positive modes $`p_+`$, we obtain

```math
(p_+)_x=E_x\partial p_+-F_x(p_+)_Z-G_x,\qquad
 (p_+)_y=E_y\partial p_+-F_y(p_+)_Z+Bv G_Z .
```

Indeed in the first expression only the constant output is lost from the positive inputs and it is exactly $`G_x`$; in the second the constant input creates a positive output. Now vary v to keep X fixed. Its equation cancels the terms with $`E_i`$, leaving $`-F_i R_Z`$ plus the displayed corrections. This gives the first row of (18). For the second exchange $`X,U`$ with $`Y,W`$, x with y and use w as Laurent variable. This restores the unit bracket, since at fixed $`x,y`$ the change $`\log w=\log D-\log v`$ reverses area with Z. The normalizations are $`[w]Y=1,\ [w^{-1}]W=Z`$; all projections including the constant are preserved with signs exchanged. Here $`p_*`$ is also a fixed polynomial of $`Y,W`$. The new coefficient in place of B is $`[w]U=Z/D`$.

Finally with $`T_2=[v^2]W^\nu`$, the coefficient of mode one in the logarithmic derivative identity for $`W^\nu`$ gives

```math
(\nu+2) C^2 T_2=\nu b'H-uZ .
```

We have $`A_2=-T_2/M,\ D_2=C^2 T_2/Z^2`$ by interchanging B,C. Since $`C=-Z/M`$, this proves (19). $`\square`$

### 8. The next degree detects the difference

Expand $`G,R,L_-`$ in ordinary total degree i in $`x,y`$ and, for the latter two, $`\chi`$, using subscripts i for the homogeneous parts at $`Z=-1`$. At general nearby Z each part is multiplied by

```math
(-Z)^{a_i},\qquad a_i=\frac{N-\nu i}{\nu+1}.
```

This follows by scaling $`u,Bv,C/v`$ by the same positive factor, which scales $`x,y,\chi,v,w`$ by its $`\nu`$-th power and Z by its $`(\nu+1)`$-st. Thus $`Z\partial_Z`$ on each piece just multiplies by $`a_i`$.

If G is not identically zero, let j be its first degree. The diagonal equation in (16) gives $`j\ge1`$. By (17), both $`G_j`$ and $`G_{j+1}`$ have zero mixed derivative. Consequently

```math
G_j=b_j(y^j-x^j),\qquad G_{j+1}=b_{j+1}(y^{j+1}-x^{j+1}),
                              \qquad b_j\ne0.                        \tag{20}
```

Importantly $`j\le\lfloor N/\nu\rfloor`$: on $`y=Mx`$ the angular coefficients in (12) are fixed at fixed Z, so G there is polynomial of at most that degree in x. The first term (20) does not vanish on this line since $`M\ne1`$. Hence $`a_i>-1`$ through $`i=j+1`$.

In degrees $`i<j`$ both boundary readings vanish. For R use induction in the first equation of (18), taking degree $`i-1`$, since

```math
1/v=1/(\chi-x)+A_2+O(\chi-x).
```

Indeed $`R_i`$ vanishes at $`x=\chi`$ and obeys $`(R_i)_x=a_i R_i/(\chi-x)`$. The only such polynomial is zero for $`a_i>-1`$. The same applies to $`L_-`$ at $`y=\chi`$. Here comparison through the simple denominators is legitimate because the readings vanish at their respective boundaries, even before differentiation in Z.

In degrees j and $`j+1`$, $`R_i`$ is independent of y, and $`(L_-)_i`$ independent of x: the right column of (18) starts in degree $`j+1`$. Set

```math
r_i(s)=R_i(\chi;s,s),\qquad l_i(s)=(L_-)_i(\chi;s,s)
```

at fixed $`\chi>0`$. At degree j the first column of (18) gives

```math
r_j(s)=(\chi-s)^{-a_j}
            \int_s^\chi (\chi-v')^{a_j}(-j b_j (v')^{j-1})\,dv',
                   \qquad l_j=-r_j .
```

In particular $`r_j`$ has strict constant sign for $`0<s<\chi`$. If using complex coefficients take out the fixed factor $`b_j`$. At the next degree $`F=r_{j+1}+l_{j+1}`$ satisfies

```math
F'(s)=\frac{a_{j+1}}{\chi-s}F(s)+
              a_j(A_2-D_2)\big|_{x=y=0,\, Z=-1}\, r_j(s).
```

The two direct derivatives of $`G_{j+1}`$ cancel by (20). If $`a_j\ne0`$, (19) and integration with weight $`(\chi-s)^{a_{j+1}}`$ from s to $`\chi`$ show $`F(s)\ne0`$ throughout $`0<s<\chi`$; the endpoint term vanishes since F vanishes there and $`a_{j+1}>-1`$. In particular $`F(\mu\chi)\ne0`$, contradicting (16) in this degree.

It follows that $`N=\nu j`$. Subtract $`b_j((MX+W^\nu)^j-X^j)`$ from $`P_*`$. This gauge polynomial has constant term (20) in degree j alone, and its two boundary readings are $`-(\chi^j-x^j)`$ and $`\chi^j-y^j`$, before multiplying by $`b_j`$. Thus it preserves both tests. No new first degree can exist by the degree bound proved above. Once G vanishes on the patch, it vanishes identically as a polynomial in $`u,b',x`$, since the change of coordinates is regular there. Setting both nonconstant W modes to zero then shows the residual polynomial $`P_*`$ vanishes. The original discrepancy was a pure gauge, impossible by normalization.

This excludes every finite discrepancy. The formal gauge converges by [R, §8]: along $`I=J=-\tau^\nu`$ the scaled root is simple since $`M\ne1`$, hence the difference in the projected first derivatives on the two original graphs is analytic in $`\tau`$; its expansion gives the one-variable gauge at $`-\tau^\nu`$ to all orders. The resulting analytic identity in the original nonsingular graph coordinates, with the common normal form $`\Phi`$, matches the two transports along the fixed connecting segment. Following this local identification over the periodic phases and excursions as in [C, §8] gives the stated conjugacy, allowing for the switch in §2. $`\square`$
