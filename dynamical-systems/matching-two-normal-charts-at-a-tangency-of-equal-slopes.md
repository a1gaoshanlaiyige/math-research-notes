# Matching two normal charts at a tangency of equal slopes
## A short orbit between two sheets and an inverse test for marked billiard lengths

*Candidate proof. Not externally peer reviewed.*

**导读。** 取一条双曲极大周期轨及其优选连接，假设周期轨恰能线性化、连接相切、两侧斜率相等。这种退化下，标长中两次远行的对称和会抹掉一阶的方向信息。我们把多一次的远行看成两张正规坐标图在同一点的拼接。图间的位移是一个小区间驻值对端点的导数。在首个可能分辨方向的阶数，位移给出的两项分别是同号乘积的积分、同向单调函数的协方差，前一项严格定号。在一个不分裂的符号条件下，一族双层稀疏标长就能还原整个解析辛轨道胚，仍允许整体反时。这里不主张这些退化条件能在真实球桌上同时出现。

### 1. Statement

Consider a bounded planar strictly convex billiard with regular real analytic boundary, with a positive parameter of period one. Write $`L_{P,Q}`$ for the maximum perimeter in Q steps with winding P and lifted increments in $`[0,1]`$. Use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$. Fix a reduced rotation $`v=p/q\in(0,1)`$ and take

```math
0<b<q,\quad pb\equiv-1\pmod q,\quad h=(1+pb)/q,\qquad
 P=p(2n+1)+2h,\quad Q=q(2n+1)+2b .
```

Use just

```math
L_{mP+pn+h,\ mQ+qn+b} .                       \tag{1}
```

Take any unbounded set of positive n and at each n any unbounded set of positive m, all integers.

At v assume a unique maximizing orbit up to cycling, hyperbolic, and a unique increasing minimizing connection modulo lift and time. Specifically, index the ordered lifted periodic sites by $`a_j`$, with $`a_{j+q}=a_j+1`$ and one step advancing p indices. For the tails

```math
z_{iq+j}-ip\ \longrightarrow\
 \begin{cases}
  a_{jp}&(i\to-\infty),\\
  a_{1+jp}&(i\to+\infty),
 \end{cases}
 \qquad 0\le j<q ,
```

require uniqueness of the minimizer of the excess negative chord length with $`q\beta(v)`$ subtracted per block, modulo shifts by whole blocks with lift correction. The other gaps are equivalent. Use the same conventions as in [O, §2] below.

Here we assume a constant exponent in the analytic hyperbolic normal form of the q-return, a tangent connection of equal slopes and

```math
1+2\chi>0,                              \tag{2}
```

with $`\chi`$ defined in (4) below. This is a condition on the ordinary Taylor expansion of the nonsingular excursion graph, not a condition on the measured data.

**Theorem.** In this class the family (1) determines the analytic symplectic dynamical germ along the union of the periodic and connecting orbits, up to overall reversal. That is, for two tables, on neighborhoods of the compact orbit sets one obtains a symplectic analytic conjugacy or an anti-symplectic analytic conjugacy to the inverse. In comparing (1), errors $`O_{n,C}(e^{-Cm})`$ for every $`C>0`$ are allowed.

There is no requirement on the odd contact order or on the multiplier beyond hyperbolicity. The theorem concerns neither global rigidity nor determination by the lengths at the centers $`(P,Q)`$ only.

**Companion inputs.** We use the following manuscripts by title.

* [O] *The one short wait inside a double Farey test*, §§2–6: uniform localization, two-variable extraction and normal action variation.
* [T] *The short wait at a tangent connection of unequal slopes*, §§2–4: the large normal chart argument. Here the charts have period two and at the repeated wait we use a change of charts instead of changing a transfer.
* [P] *One trace splits the two excursions of a marked billiard polygon*, §§1–2: notation, localization of the central word and leading costs only, **not** its inverse theorem. The exponent here is constant.
* [F] *A single Farey sequence and the local normal form of a convex billiard*, Theorem 1: recovery of each central return normal form.
* [A] *A four-excursion test for the marked germ of a convex billiard*, §§2, 5–8: symmetric graph coordinates, the single-edge differential identity, and gauge normalization and transport. Its additional four-excursion tests are not inputs. We recall the local identities needed below.

### 2. Symmetric variables and the word

Use the notation of [A, §2]. In canonical coordinates with area $`dX_0\wedge dY_0`$, the q-return is

```math
(X_0,Y_0)\mapsto(\mu X_0,Y_0/\mu),\qquad
             0<\mu=e^{-\ell}<1,\qquad I=X_0Y_0 .
```

Use the same sufficiently large integer R in both tables. The excursion from $`-Rq`$ to $`Rq+b`$ is

```math
(I/w_0,w_0)\mapsto(u_0,J/u_0),\qquad r=\log w_0,\quad
            s=\log(-u_0),\quad dS=r\,dI+s\,dJ.
```

At the connection $`I=J=S=0`$; by a constant normal gauge take both logs to have limit $`r_*`$. Tangency of equal slopes means that in regular coordinates $`I,s`$ one has

```math
\begin{aligned}
  J&=I+c^{-\nu}(s-r_*)^\nu+
        O(I^2, I(s-r_*),(s-r_*)^{\nu+1}),\\
  r-r_*&=-(s-r_*)+O(I,(s-r_*)^2),\qquad \nu\ge3\text{ odd},\quad c>0 .
 \end{aligned}                                                       \tag{3}
```

The remainder notation refers to analytic ideals. As in [A] put

```math
L=I+J,\quad \omega=(s-r)/2,\quad
  \mathcal D=S-r_*L-\omega(J-I),\qquad
                 \chi=[L\omega^2]\mathcal D .                        \tag{4}
```

Indeed $`L,\omega`$ are nonsingular graph coordinates and
$`\mathcal D_L=(r+s)/2-r_*,\ \mathcal D_\omega=I-J`$.
Transition to a different constant normal gauge merely shifts the log origins before equalizing them; moving the cuts by full q-blocks in this linear normal form adds only constants to the logs. A change of analytic normal gauge tangent to the identity affects (4) only from weight $`2\nu>\nu+2`$, for weights $`\nu,1`$ on $`L,\omega`$, by the gauge calculation recalled in §6. Transposition under reversal negates $`\omega`$.

Put

```math
\begin{gathered}
      k=n-2R,\quad t=\mu^k,\quad \tau=t^{1/\nu},\quad
      x=-e^{2r_*}<0,\quad y=\mu x,\quad H=y-x,\quad u_*=H^{1/\nu}>0,\\
   I=tX,\quad J=tY,\quad \omega=c\tau w,\quad r-r_*=c\tau U,\quad
           s-r_*=c\tau W,\qquad D(\Gamma,w)=\frac{\mathcal D(t\Gamma,c\tau w)}{ct\tau}.
 \end{gathered}
```

Then with a real constant d,

```math
\begin{aligned}
 D&=D^0+\tau(c\chi\Gamma w^2+d w^{\nu+2})+O(\tau^2),
              \qquad D^0=-w^{\nu+1}/(\nu+1),\\
 \Gamma&=X+Y,\qquad X-Y=D_w,\qquad U=D_\Gamma-w,\qquad W=D_\Gamma+w .
 \end{aligned}                                                       \tag{5}
```

These are analytic on fixed bounded sets through $`\tau=0`$. The transfer after an excursion, with wait of k or $`k+1`$ returns labeled by $`z=x`$ or y respectively, obeys

```math
Y=X',\qquad \log(Y/z)=c\tau(W+U'),\qquad
     \mathcal A_z=tY(\log(Y/z)-1+2r_*)-S .                           \tag{6}
```

A prime means the next excursion. By [P, §2] and [T, §2] the centered negative perimeter is the sum of these actions: subtract from the negative length the total step count times $`\beta(v)`$ and the excursion count times $`\beta'_+(v)/q`$. The state differential of $`\mathcal A_z`$ is terminal minus initial for $`\alpha=t r\,dX`$.

By continuity (1) gives each central $`L_{P,Q}`$. The center has two excursions A and B with limiting pairs of scaled actions $`(x,y),(y,x)`$. It is unique and hyperbolic for large n by [P, §2]: both roots $`u_*,-u_*`$ in (5) are simple. The values $`\beta(v),\beta'_+(v),\mu,x,\nu,c`$ agree in any comparison, by taking limits in succession in the central expansion [P, (6)]

```math
D_*=-L_{P,Q}-Q\beta(v)-2\beta'_+(v)/q
    =-t(x+y)-2ct\tau\,\frac{\nu}{\nu+1}H^{1+1/\nu}+o(t\tau).
```

Since $`Q(pn+h)-P(qn+b)=1`$, [F] gives the whole central exponent function $`\phi`$ in canonical product $`J_c`$, for each retained large n. We therefore know the germs

```math
J_c=ct\tau Z,\qquad
 \lambda(Z)=e^{-\phi(J_c)},\quad
 \mathcal W=D_*+\int_0^{J_c}\phi(j)\,dj,\quad
                 N_0=\mathcal W-J_c\phi(J_c).                       \tag{7}
```

**The inner word.** Every maximizing polygon for (1), uniformly in m as n increases, has the cyclic word

```math
C(AB)^m .
```

C has both actions tending to x, i.e. it is the junction of two consecutive short waits. To verify this, use the threshold of [O, §2]. Write $`D'=2m+1,\ N=nD'+m`$; the marking is $`(pN+hD',qN+bD')`$. Let $`M_j`$ be the first i reaching the threshold in $`z_{iq+jb}-ip-jh`$ for the lifted polygon. The translate ordering gives
$`M_{j+D'}=M_j+N`$ and $`M_{j+l}-M_j`$ equal to the floor or ceiling of $`lN/D'`$: the sign of a shift by $`a q+l b`$ less the corresponding site correction is that of $`aD'-l N`$. Use $`l=1,2`$; there are m long gaps and no adjacent long gaps. Removing the excursion length gives the stated waits. The uniform convergence argument at arbitrary crossings in [O, §2] applies verbatim: periods and minimum spacing tend to infinity, rotation tends to v from above, and the threshold pins the unique limiting connection. Thus (6) first gives the indicated limiting scaled actions and (5) gives $`w\to u_*,-u_*,0`$ on A,B,C.

Leave the variable w of C free. The log equations and all graph equations except the one for $`X-Y`$ at C determine every action and the other w's in these boxes with uniform analytic bounds. Indeed, using the matched actions and the w's as unknowns, at zero the log equations are diagonal in actions and the other equations have simple w pivots. The inverse has bounded row sums independent of m; each equation depends on a bounded number of variables. Equivalently one contracts after applying this inverse in the supremum norm. With w near zero, the two actions of C are

```math
X_C=x+c\tau x(-u_*-w)+O(\tau^2),\qquad
     Y_C=x+c\tau x(w-u_*)+O(\tau^2).
```

Thus its residual $`X_C-Y_C-D_w(X_C+Y_C,w)`$ equals

```math
w^\nu+2c|x|(1+2\chi)\tau w+
                      O(\tau w^{\nu+1},\tau^2).                    \tag{8}
```

By (2) this is strictly increasing in a fixed small real interval for small positive $`\tau`$, with a unique simple real zero there.

### 3. Two charts and one transition

Use indices $`i=A,B`$, next index $`i'`$, and write $`(x_i,y_i)=(x,y),(y,x)`$, respectively. Thus $`y_i=x_{i'}`$.

**Lemma 1.** For arbitrarily large fixed R' and sufficiently small $`\delta>0`$, each regular excursion has a chart in

```math
|\xi|,|\eta|<R',\quad |Z|<\delta,\qquad Z=\xi\eta,
```

with $`dX\wedge dU=d\xi\wedge d\eta`$, analytic through $`\tau=0`$. The ordinary transfer (6) from i to $`i'`$ has the form

```math
\mathcal N_i:(\xi,\eta)\mapsto(l_i\xi,\eta/l_i),\qquad
       l_i=\tau\Lambda_i(Z),\quad \Lambda_i(0)\ne0,\qquad l_A l_B=\lambda .
```

The last equality concerns physical parameters. The compatibility holds in particular for $`\xi,\eta'`$ of modulus at most $`R'/2`$, with $`Z=l_i(Z)\xi\eta'`$ near zero. The charts depend analytically also on arbitrary small polynomial perturbations of scaled D. At $`\tau=0,D=D^0`$,

```math
\begin{gathered}
   W_i=w_i=u_i+B_i\xi-\eta,\qquad U_i=-W_i,\qquad
   [w_i^\nu]_0=y_i-x_i,\qquad [w_i^\nu]_1=-\xi,\\
   X_i=x_i-[w_i^\nu]_+,\qquad Y_i=y_i+[w_i^\nu]_- .                \tag{9}
 \end{gathered}
```

Here brackets select modes (exponent difference in $`\xi,\eta`$); + and − indicate all strictly positive and strictly negative modes. We have $`u_B=-u_A,\ B_B=B_A,\ B_i(0)=-1/(\nu u_*^{\nu-1})`$.

**Proof.** We give the changes to [T, Lemma 1]. In the same Banach norm
$`\sum |f_{jh}|(1+|j-h|)(R')^{|j-h|}\delta^{\min(j,h)}`$
take $`[X_i]_1=\xi`$, $`[Y_i]_0=[X_{i'}]_0`$, and for $`j>0`$ impose

```math
[Y_i]_j=l_i^j[X_{i'}]_j,\qquad [X_{i'}]_{-j}=l_i^j[Y_i]_{-j}.
```

The free modes are $`[X_i]_0,[X_i]_{\ge2},[Y_i]_-`$, with the whole $`w_i`$ and $`\Lambda_i(Z)`$. Impose the graph (5) and

```math
\begin{aligned}
  [\log(Y_i/y_i)-c\tau W_i]_j&= l_i^j[c\tau U_{i'}]_j && (j\ge0),\\
  [\log(X_{i'}/y_i)-c\tau U_{i'}]_{-j}&=l_i^j[c\tau W_i]_{-j} &&(j\ge2),\\
  [U_i\partial X_i]_0&=Z,\qquad \partial=\xi\partial_\xi-\eta\partial_\eta .
 \end{aligned}                                                       \tag{10}
```

Divide the log equations outside mode zero by $`\tau`$. As in [T], dilate the negative modes of Y by powers of a small constant and its positive modes by reciprocal powers before taking the log, then undo on the projected modes only; use opposite dilations for X. The shrinking factors and $`l_i`$ make the logs converge in norm, and the divided equations are analytic. The projected area pairing is bounded in this norm.

At zero the means are prescribed by the log equations, high modes of w vanish, the area gives $`[w_i]_{-1}=-\eta`$, and the two graph pivots give (9) with triangular diagonal $`\nu u_*^{\nu-1}`$ at $`Z=0`$. All remaining modes follow linearly; the positive first log equation gives $`\Lambda_i=cy_i B_i`$. These steps invert the linearization as well, as in [T]: after solving the high modes, their variations entering area are known, and shifts and division of a vanishing constant mode by Z are bounded on the respective images. Hence analytic implicit solution works on both charts, with the stated perturbations.

For the unused mode set
$`E_i=\log(Y_i/y_i)-c\tau W_i-c\tau U_{i'}\circ\mathcal N_i`$.
As germs at physical small positive $`\tau`$, it has only mode $`-1`$. The same argument also works for small perturbations. Since

```math
dY_i\wedge dE_i=c\tau\big(dX_i\wedge dU_i-
             \mathcal N_i^*(dX_{i'}\wedge dU_{i'})\big),
```

the zero mode of its Jacobian is zero: (10) makes the two zero-mode densities one. Thus $`\partial_Z[E_i\partial Y_i]_0=0`$, and $`E_i=0`$ since $`[Y_i]_1=l_i\xi`$. Cycling twice makes each area density invariant under the contracting normal multiplier, hence it is one. Compatibility at the larger points follows by continuation in $`\xi,\eta'`$, as the matched action stays near $`y_i`$. The canonical area scale identifies the product multiplier in (7). This proves the lemma. $`\square`$

**Joining at C.** Use both normal charts on one graph point, with the same Z. In chart A take $`\eta_A`$ near $`u_*`$, in B take $`\xi_B`$ near $`u_*/B_B(0)`$. At $`Z=\tau=0`$ these are the points $`w=0`$ on the two axes. For small $`w,Z,\tau`$ one may solve for these coordinates using w separately, by (9). Write $`X_A(w),Y_B(w)`$ for the resulting evaluations. The charts match precisely when

```math
F=X_A-Y_B-D_w(X_A+Y_B,w)=0.                 \tag{11}
```

Indeed the graph can use $`X,w`$ or $`Y,w`$ as regular coordinates. At $`Z=0`$, the A point receives an ordinary step from B and the B point feeds an ordinary step to A, with the neighboring states near the respective centers by Lemma 1. Thus $`X_A,Y_B`$ have the expansions in (8)'s calculation. At $`\tau=0`$, (9) gives

```math
X_A=x+\frac Z{u_*-w}+O(Z^2),\qquad
        Y_B=x+\frac Z{u_*+w}+O(Z^2).
```

Consequently

```math
F_w=\nu w^{\nu-1}+2c|x|(1+2\chi)\tau+\frac{2Z}{u_*^2}
                  +O(\tau w^\nu,\tau^2,Zw,Z\tau,Z^2).
```

For each small positive $`\tau`$ the germ of the simple real solution at $`Z=0`$ continues to a fixed interval $`0<Z<\delta'`$, by this derivative and opposite signs at fixed small endpoints. For each Z in that interval it tends to zero w: at $`\tau=0`$ transposition gives this root by (9), and it is simple. Uniformity holds over compact analytic interpolations retaining (2). In particular at any fixed such Z the solution is analytic through $`\tau=0`$, also for small perturbations of scaled D.

### 4. The extra observable

For fixed sufficiently late n the measured lengths give the germ

```math
\zeta(Z)=\frac{\xi_A}{l_B\xi_B}              \tag{12}
```

on this transition. It has a simple zero, since $`\xi_A=Z/\eta_A`$. To prove this, on each chart write $`\alpha=ct\tau\eta\,d\xi+dV_i`$. Subtract terminal minus initial $`V_i`$ (using their respective chart indices) from each transfer action. On the ordinary step the result $`N_i(Z)`$ has differential $`J_c\,d\log l_i`$ and depends only on Z. By central values and (7),
$`N_A+N_B=N_0`$. With $`Z=Z(\zeta)`$ the inverse germ put

```math
\mathcal L(\zeta)=N_B(Z)+V_A(C)-V_B(C).
```

Here the two evaluations of C use (11). Their differential difference is $`J_c\,d\log(\xi_B/\xi_A)`$, hence

```math
d\mathcal L=-ct\tau Z\,d\log\zeta .           \tag{13}
```

The closed word starts at C in chart B, repeats $`B\to A\to B`$ m times and ends at C in chart A after one last $`B\to A`$. Therefore it satisfies

```math
\zeta=\lambda(Z(\zeta))^m,\qquad
        \text{total centered cost}=\mathcal L(\zeta)+mN_0(Z(\zeta)).
                                                                         \tag{14}
```

For fixed late n and large m there is a real solution near zero. It gives a real stationary word since $`\xi`$ decreases in modulus and $`\eta`$ decreases backwards on the chain, and both outer coordinates are within the continued range in Lemma 1. All intermediate points are in the regular boxes of §2: their two normal coordinates are $`O(\tau)`$, with bounded outer coordinates. At fixed n take m sufficiently large, so the two coordinates of C are as close to the axis solutions as necessary. Uniqueness in (8) identifies this word with the measured one.

As in [O, Lemma 2], writing $`v_m=\lambda(0)^m`$, the solution is $`\zeta=v_m T(v_m,mv_m)`$ with T analytic and $`T(v',0)=1`$. Indeed it satisfies
$`T=\exp((mv_m)T\log(\lambda(Z(\zeta))/\lambda(0))/\zeta)`$.
The centered cost less $`mD_*`$ is analytic in the same two variables. A first differing total degree gives $`v_m^j`$ times a nonzero polynomial in m, impossible under the precision allowed in (1). Setting the second variable to zero recovers $`\mathcal L`$. By (13) we have proved (12). Equality of these germs extends along the positive Z interval in §3, whether or not it is sampled.

Both (7)'s central normal action and (12) are invariant under transposition. Indeed reverse the ordinary charts, swapping $`\xi,\eta`$ and exchanging the indices. Each labeled wait retains its multiplier, while the ratio $`\xi_A/\xi_B`$ becomes $`\eta_B/\eta_A`$, the same ratio. Reinstating the chart normalization amounts to rescaling $`\xi_i,\eta_i`$ by reciprocal functions of Z, which leaves (12) unchanged. This argument uses (11)'s central matching branch, not a choice among several extrema. Alternatively the formal normal charts differ only by such rescalings: a canonical germ intertwining the same two-step normal form preserves Z by invariance and area and has modes $`1,-1`$ respectively. The stated rescaling identities extend over the matching points by analyticity.

### 5. The separated edges

At $`\tau=0`$, with scaled polynomial perturbations of $`D^0`$ retained, the two chart equations separate. We recall [A, §5], writing x,y for the means on an edge, locally independent until restricted. For fixed $`Z\ne0`$ take Laurent variable $`v'=e^p`$ by $`\xi=d_i v',\eta=Z/(d_i v')`$; here p is now a phase coordinate. Balance the coefficients $`U_{-1}=W_1=\rho`$, writing subscripts for Laurent coefficients. This is possible since

```math
\begin{gathered}
     X=x+[X]_+,\qquad Y=y+[Y]_-,\qquad
     U_j=0\ (j\le-2),\quad W_j=0\ (j\ge2),\\
                       X_1U_{-1}=Y_{-1}W_1=Z .                    \tag{15}
 \end{gathered}
```

These follow from (10), with the last equality by exactness. With $`\rho`$ so chosen, (9) at base reads

```math
w=u+\rho(v'-1/v'),\quad b'=-\rho^2,\quad H=y-x=[w^\nu]_0,\qquad
                   2Z=[w^{\nu+1}]_0-uH .                           \tag{16}
```

Indeed $`\rho^2=Z B_i`$ at base. Use opposite u and the same $`\rho`$ on the opposite edge. We can take $`\rho>0`$ for real negative Z near zero and continue the square root to the measured side. The balanced multiplier satisfies

```math
\lim_{\tau\to0} l_i d_i/(\tau d_{i'})
                      =cy_i\,\rho_i\rho_{i'}/Z                    \tag{17}
```

also with the scaled perturbations, by the first log mode of (10) and $`X_1=Z/\rho`$. Here the $`d_i`$ are taken at the limiting charts.

Use $`{\rm ct}=[\,]_0`$ and the function

```math
\mathcal F={\rm ct}\{D+w(Y-X)\}-Z\log(X_1Y_{-1}).
```

If $`\delta_P`$ means a derivative in direction P of D, then

```math
\mathcal F_x=U_0,\quad \mathcal F_y=W_0,\quad
  \rho^2=Z^2 e^{\mathcal F_Z},\qquad
  \delta_P\mathcal F={\rm ct}\,P,\qquad
               \mathcal F_{xy}=\partial_Z(\rho^2).                \tag{18}
```

The first four formulas follow by differentiating the potential, since $`U_{-1}dX_1+W_1dY_{-1}`$ are the only nonconstant-mode contributions before differentiating the logarithm. The last follows from the constant mode of $`\Omega\wedge\Omega=0`$ for
$`\Omega=dU\wedge dX=-dW\wedge dY`$, as in [A, (18)].

Here are details of continuation to another angular patch. At each fixed perturbation order (15) is solvable by finite Laurent polynomials wherever the two pivots in (16) are nonsingular and $`\rho\ne0`$. One may first fix $`X_1`$, solve high modes of w from U,W, use $`U_{-1}=Z/X_1`$, and solve the mean and first mode of $`Y-X`$. The other modes of X,Y then follow; finally balance. This is the recursion of [A, §5]. Perturbation derivatives of $`\mathcal F`$ at base are rational in $`u,b'`$ and polynomial in $`\gamma=x+y`$. At the equator

```math
u=0,\quad b'=-1/4,\quad Z=Z_0
```

the pivots are nonsingular and $`Z_0\ne0`$, directly from (16): H is odd in u with nonzero linear coefficient, Z even with a nonzero multiple of $`(b')^{(\nu+1)/2}`$ at $`u=0`$.

We also need continuation of the derivatives of

```math
\Delta p=p_A-p_B
```

at the seam (11) at $`\tau=0`$. Ignore locally constant choices of logarithms when taking derivatives. At base put $`u=u_A`$; the seam has $`w=0`$ and

```math
v'_A=\frac{\sqrt{u^2+4\rho^2}-u}{2\rho},\qquad
             v'_B=1/v'_A ,                                        \tag{19}
```

with the square root tending to $`u_*`$ at the starting point. Indeed $`w_A(v')=-w_B(1/v')`$ and $`Y_B(1/v')=X_A(v')`$, and the stated solution uses the axes in §3. At fixed order the derivatives of $`\Delta p`$ are rational in $`u,\rho,\sqrt{u^2+4\rho^2},\gamma`$, by implicit differentiation of matching in the graph, using (15). The Jacobian for that differentiation is nonzero on the initial open patch by the derivative in §3 and the two nonzero axis pivots.

For homogeneous directions give $`u,\rho`$ weight one, $`x,y`$ weight $`\nu`$, Z weight $`\nu+1`$; a perturbation parameter of a polynomial of weight N has weight $`\nu+1-N`$. Then $`\mathcal F`$'s derivatives in those parameters scale as derivatives of a homogeneous quantity of weight $`\nu+1`$ (the extra logarithmic term before differentiation is parameter-independent), while $`\Delta p`$ has weight zero. These rules follow by rescaling (15) and the matching, with balanced phases unchanged. Accordingly any homogeneous identity of the derivatives along $`y=\mu x`$ on the starting patch continues to (19) near $`u=0,\rho=1/2`$, on that same plane. In detail, scaling the starting points with varying Z by a common factor on $`u,\rho`$ covers an open patch by (16). With $`\gamma=(1+\mu)H/(\mu-1)`$ the identity is rational on the irreducible quadratic surface $`s^2=u^2+4\rho^2`$, where s stands for the square root. Thus it holds where defined, in particular close to $`(u,\rho,s)=(0,1/2,1)`$. At the equator the matching Jacobian degenerates; §7 removes that degeneracy.

### 6. First discrepancies

As in [A, §§2, 6], normalize the normal gauge at every weight $`\nu j,\ j\ge2`$, by removing $`\Gamma^{j-1}w^\nu`$ there. Indeed an infinitesimal gauge with primitive $`I^j`$ changes $`\mathcal D`$ by $`I^j-J^j`$; its leading polynomial is proportional to
$`(\Gamma-w^\nu)^j-(\Gamma+w^\nu)^j`$, unchanged through that weight by integrating the gauge step. The normalization respects reversal. Use formal normalized graphs for finding a first difference, but only finite analytic normalizations in comparisons.

Split the two physical functions $`\mathcal D`$ in (4) as $`A+\Delta,\ \widetilde A+\widetilde\Delta`$, even and odd in $`\omega`$. Let $`N_R,N_P,N_Q`$ be the first weights in $`A-\widetilde A,\ (\Delta+\widetilde\Delta)/2,\ (\Delta-\widetilde\Delta)/2`$ respectively, using infinity for zero. Suppose

```math
N=\min\{N_R,N_P+N_Q-(\nu+1)\}<\infty .
```

Take the corresponding leading **scaled** polynomials R,P,Q, so a physical term $`\mathcal P`$ gives
$`\mathcal P(t\Gamma,c\tau w)/(ct\tau) =\tau^{N_P-\nu-1}(P+O(\tau))`$.
Here R denotes a polynomial, not the cut. Use the operator at the base graph

```math
\mathcal B=\delta_R+2\delta_P\delta_Q,\qquad
    E=\mathcal B\mathcal F,\qquad G_P=\delta_P\mathcal F,
                   \qquad G_Q=\delta_Q\mathcal F,                  \tag{20}
```

omitting a first or mixed term whose weight exceeds N.

**Lemma 2.** On the plane $`y=\mu x`$ near the equator,

```math
E=0,\qquad \mathcal B\Delta p=0 .        \tag{21}
```

**Proof.** For an invariant analytic under the indicated scaled perturbations compare the two physical graphs first by changing the even part, then by the mixed derivative on the square

```math
\widetilde A+z_1(\Delta+\widetilde\Delta)/2+
                      z_2(\Delta-\widetilde\Delta)/2,\qquad
                      -1\le z_1,z_2\le1 .
```

Half the integral of this derivative is exactly the remaining difference by transposition. Division by $`\tau^{N-\nu-1}`$ and the limit on the retained subsequence therefore give (20) applied to the limiting invariant, with the factor two in the mixed case. All interpolations preserve (2), since only the even part determines $`\chi`$. If an odd component has been normalized to zero to arbitrarily high weight, use reversal if needed and the first derivative on any residual difference beyond N.

For the central comparison use $`\mathcal W/(ct\tau)`$ in (7). Its first variation with respect to scaled D is minus the sum of the constant terms of the direction evaluated on the two actual charts, as in [O, (13)] and [A, §6]. Indeed at fixed projected actions the derivative of $`S/(ct\tau)`$ is precisely the derivative of D by stationarity in w. The variations of the chart primitives telescope in constant mode, and the terminal term $`J_c\,\delta\log\lambda`$ cancels the variation of $`-J_c\phi`$ in $`N_0`$. This proof first works as germs and then extends to fixed small Z by the charts. Thus the needed derivatives, whether or not the action itself contains logarithms in $`\tau`$, have analytic limits given by minus the corresponding derivatives of $`\mathcal F`$ summed over A and B. Uniformity follows from Lemma 1. The two contributions of E are equal by symmetry, so $`E=0`$ at the initial means for all small Z.

Next apply the comparison at fixed sufficiently small positive Z to $`\log(\tau\zeta)`$ with any consistent local logarithm. By §3 and (17) its limit, with derivatives, is

```math
\Delta p-\log(cx\rho_A\rho_B/Z).
```

By (18) the log-product contributes half the sum of the two $`E_Z`$, which vanish. This gives the second identity in (21). All evaluations use the analytic branch in §3; transposition holds for the interpolants by the chart argument of §4. Both identities are homogeneous by the choice of N and so continue as stated by §5. $`\square`$

The first identity alone rules out a purely even discrepancy. By (18) we have

```math
G_{P,xy}=\partial_Z(\rho^2 G_{P,Z}),\qquad
          E_{xy}=\partial_Z\{\rho^2(E_Z+2G_{P,Z}G_{Q,Z})\},         \tag{22}
```

with $`\rho`$ evaluated at base and the mixed term omitted if absent. Here and below Taylor degrees in x,y are **ordinary** degrees at $`x=y=0`$, with Z near $`Z_0`$. In the unmixed case a first nonzero term of E must be symmetric with zero mixed derivative, a multiple of $`x^i+y^i`$, impossible by (21). If $`G_R`$ is zero identically, rational continuation to $`b'=0`$ gives $`R(\gamma,u)=0`$, since with the nonconstant modes removed (18)'s constant term is just evaluation at the means. This too is impossible.

We may now assume the mixed term is present. The first nonzero degrees j and $`j'`$ for $`G_P,G_Q`$ have the following properties from [A, §7]:

```math
\begin{aligned}
 G_P&=b_P(y^j-x^j)(Z/Z_0)^{d_P/(\nu+1)}+O((|x|+|y|)^{j+1}),\\
              d_P&=N_P-\nu j\ \text{is even and nonzero},\quad b_P\ne0 ,
 \end{aligned}                                                       \tag{23}
```

and likewise for Q. To recall the check, let the highest $`\Gamma`$-power in P be $`a_P\Gamma^l w^r`$, r positive odd and $`r\ne\nu`$ by normalization. The coefficient of $`\gamma^l`$ in $`G_P`$ at fixed H,Z is $`a_P[w^r]_0`$, which has a nonzero H derivative at the equator by (16). Hence $`j\le l+1`$, with the parity of $`l+1`$ by scaling by $`-1`$. Thus $`d_P=r-\nu+2\nu i`$ for some $`i\ge0`$, even and nonzero. Skew symmetry, (22) and scaling give (23), with $`j\ge1`$. Successively through degree $`j+j'+1`$, E has zero terms: the mixed source has degree at least $`j+j'`$, and each homogeneous term up to the indicated degree has zero mixed derivative after the lower terms vanish. Symmetry and the first equation of (21) finish this induction.

### 7. A Hamiltonian for keeping a point fixed

Work in the single-edge problem (15) at fixed $`\gamma`$, near the equator. We transport the *same* point of the graph as H varies. In the coordinates $`(Z,p,H)`$ this is a Hamiltonian flow with Hamiltonian

```math
J=\rho\cosh p+\tfrac12\mathcal F_\gamma .
```

Here J is a new symbol, no longer the outgoing product. More precisely

```math
\Omega=dU\wedge dX=dZ\wedge dp+dH\wedge dJ,\qquad
          \dot Z=-J_p,\qquad \dot p=J_Z ,                            \tag{24}
```

where dot denotes derivative in H. Indeed by the two representations of $`\Omega`$ and (15), its only modes are

```math
\begin{aligned}
      -1 &: d(\rho e^{-p})\wedge dx,\\
       0 &: d\mathcal F_x\wedge dx+(d\log\rho-dp)\wedge dZ,\\
       1 &: -d(\rho e^p)\wedge dy .
 \end{aligned}
```

Putting $`dx=-dH/2,\ dy=dH/2`$ and using (18) yields (24). On each fixed-H slice the chart is a local isomorphism since the form is nondegenerate. The kernel of $`\Omega`$ is precisely the motion preserving X,U.

Let $`h'>0`$ be small, $`\gamma=T h'`$ with $`T=(1+\mu)/(\mu-1)<-1`$. Work from $`H=-h'`$ to $`H=h'`$, with

```math
x=(\gamma-H)/2,\qquad y=(\gamma+H)/2,\qquad
              Z(-h')=Z(h')=Z_* ,
```

where $`Z_*`$ is near $`Z_0`$. At the two ends we are on the two charts B and A. By (19) their phases tend to zero as $`h'\to0`$; so the matching at fixed graph point is exactly (24) with the two endpoint conditions, on the solution near zero phase. It is nonsingular after dividing the endpoint difference in Z by $`2h'`$: the new equation at zero is $`-\rho\sinh p=0`$ with nonzero pivot. In particular at small $`h'\ne0`$ the matching Jacobian in §5 is nonzero. This proves also that continuation to this patch includes the seam responses of (21). The argument is valid in any finite jet of the scaled perturbations: all coefficients in (15) are analytic on the patch, and the local inverses and flow exist jet by jet by ordinary differentiation. It needs no convergence in the perturbations at distant angles.

The stationary action

```math
\mathcal S=\int_{-h'}^{h'}(J+p\dot Z)\,dH
```

has endpoint derivative $`\partial_{Z_*}\mathcal S=p(h')-p(-h')=\Delta p`$. Its first variation in a polynomial direction P is $`\int J_P\,dH`$, with $`J_P`$ the partial derivative at fixed phase and Z. In particular (21) says

```math
\partial_{Z_*}\mathcal B\mathcal S=0 .      \tag{25}
```

### 8. The sign of the mixed response

Write $`\rho_*=\tfrac12(Z_*/Z_0)^{1/(\nu+1)}`$, the base value at $`x=y=0`$. Use the notation

```math
\begin{gathered}
      C_P=\frac{b_Pd_P}{(\nu+1)Z_*}(Z_*/Z_0)^{d_P/(\nu+1)},\\
      D_j=y^j-x^j,\qquad S_j=y^j+x^j,\qquad
      \overline S_j=\frac1{2h'}\int_{-h'}^{h'} S_j\,dH,
 \end{gathered}
```

and likewise $`C_Q`$ with $`j'`$. All errors below can also be differentiated in $`Z_*`$, by analyticity on a fixed smaller patch and rescaling H by $`h'`$.

At base $`p=O(h'),\ Z-Z_*=O(h'^2)`$ by the implicit equation and (24). The path derivatives $`p_P,Z_P`$ satisfy

```math
\begin{aligned}
       Z_P&=O(h'^{j+1}),\\
       p_P&=\tfrac12 C_P(S_j-\overline S_j)+O(h'^{j+1}).            \tag{26}
 \end{aligned}
```

Indeed, (18), (23) give $`J_P=(\rho\cosh p)G_{P,Z}/2+G_{P,\gamma}/2`$, hence

```math
J_{P,p}=O(h'^{j+1}),\qquad
              J_{P,Z}=\tfrac12 C_P\partial_H S_j+O(h'^j)
```

since $`\partial_\gamma D_j=\partial_H S_j`$. The forced linearized equations first give $`p_P=O(h'^j)`$, $`Z_P=O(h'^{j+1})`$: with zero initial perturbations these follow by integration on the short interval, and the initial phase correction costs only $`O(h'^j)`$ by the divided endpoint pivot. Next $`\dot p_P=\tfrac12 C_P\partial_H S_j+O(h'^j)`$ and
$`\dot Z_P=-\rho_* p_P+O(h'^{j+1})`$.
Both endpoint values of $`Z_P`$ are zero, giving exactly (26). The same argument applies to Q.

Differentiating the first variation and using (20) gives

```math
\mathcal B\mathcal S=
           \int_{-h'}^{h'}\{\mathcal B J+2J_{P,Z} Z_Q+2J_{P,p}p_Q\}\,dH
```

with $`\mathcal B J`$ at fixed Z,p. By (18),

```math
\mathcal B J=\tfrac12 E_\gamma+
       \tfrac12\rho\cosh p\,(E_Z+G_{P,Z}G_{Q,Z}).
```

As E vanishes through degree $`j+j'+1`$, its terms here are $`O(h'^{j+j'+1})`$. The term $`J_{P,p}p_Q`$ has the same bound. For the remaining path term integrate by parts:

```math
\int J_{P,Z}Z_Q\,dH
       =\int \dot p_P Z_Q\,dH + O(h'^{j+j'+2})
       =\rho_*\int p_P p_Q\,dH+O(h'^{j+j'+2}).
```

In particular the sign is **positive**, since $`\dot Z_Q=-\rho_*p_Q`$ to leading order. We conclude

```math
\mathcal B\mathcal S=
      \frac{\rho_* C_P C_Q}{2}\int_{-h'}^{h'}
          \big\{D_jD_{j'}+(S_j-\overline S_j)(S_{j'}-\overline S_{j'})\big\}\,dH
            +O(h'^{j+j'+2}).                                      \tag{27}
```

This integral is a nonzero constant times $`h'^{j+j'+1}`$. Indeed x and y are both strictly negative. After extracting $`(-1)^{j+j'}`$, the first product is strictly positive off $`H=0`$; the second has nonnegative integral since $`(-1)^j S_j`$ and $`(-1)^{j'}S_{j'}`$ are both nondecreasing functions of $`|H|`$. This last assertion includes the constant case, and the sign of the covariance follows by integrating the product of differences over two independent copies.

Finally $`\rho_* C_P C_Q`$ is a nonzero constant times

```math
(Z_*/Z_0)^{(d_P+d_Q-2\nu-1)/(\nu+1)}.
```

Its exponent is not zero by the evenness in (23). Thus (27) contradicts (25). This argument uses only the two regular edges and their change of charts. No additional observation at $`x=y`$ is required.

We have proved formal equality of the normalized graphs up to transposition. As in [A, §8], the remaining formal gauge is convergent: along $`I=-s_0^\nu,\ J=-d_0s_0^\nu`$ with fixed $`0<d_0\ne1`$, each projected first derivative $`S_1`$ is analytic in $`s_0`$ by the simple scaled root. Their difference there equals the formal one-variable gauge derivative at $`-s_0^\nu`$ to every order, since every finite gauge adds precisely its derivative and high weighted agreement gives arbitrarily high agreement on that ray. Thus the gauge derivative has positive convergence radius. The actual nonsingular graphs agree after this analytic change by equality of all Taylor coefficients. Transport in the common q-return chart and along the finite excursion, as in [A, §8], gives the claimed conjugacy. $`\square`$

**Scope of (2).** It guarantees that the matching detected by the perimeter is the branch reaching (19). At the opposite sign (8) can have three nearby real roots. The argument has not replaced selection of the measured branch by formal choice of a root.
