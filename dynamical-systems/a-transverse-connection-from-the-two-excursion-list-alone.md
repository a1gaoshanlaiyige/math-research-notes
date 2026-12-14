# A transverse connection from the two-excursion list alone
## A divided difference at unequal centers

*Candidate proof. Not externally peer reviewed.*

**导读。** 只用两次远行的那一列标号，能不能分辨连接的方向？若周期轨附近恰好线性化，不能靠改变停留时间产生连续的斜率比。这里改读两个正规坐标系在同一次额外远行上的交点。连接横截时，两个坐标系的极限只是不同的平移。第一次看得见方向的混合变分里，恰好相等的指数要各分一半。分完以后，接合式最高几项先消去两个对角导数，剩下一项由严格同号的不放回抽样权决定。

### 1. Statement

Consider a bounded strictly convex planar billiard with regular real analytic boundary, positively parametrized with period one. Let $`L_{P,Q}`$ denote the maximum perimeter with Q steps and winding P, taking lifted increments in $`[0,1]`$. Use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$. Fix a reduced $`v=p/q\in(0,1)`$ and take

```math
0<b<q,\qquad pb\equiv-1\bmod q,\qquad h=(1+pb)/q,\qquad
 P=p(2n+1)+2h,\quad Q=q(2n+1)+2b.
```

Retain any unbounded sequence of positive integers n and, at each such n, any unbounded sequence of positive integers m. Use only

```math
L_{mP+pn+h,\ mQ+qn+b}.                     \tag{1}
```

Suppose the maximizing orbit at v is unique up to cycling and hyperbolic. Assume that the increasing minimizing connection is unique up to shift and lift, and transverse. More precisely, with the periodic sites indexed in increasing order by $`a_i`$, $`a_{i+q}=a_i+1`$, one step advancing p sites, use the minimizer of the excess negative length (subtract $`q\beta(v)`$ per q steps) with phases

```math
z_{iq+j}-ip\ \longrightarrow\
  \begin{cases}
     a_{jp}&i\to-\infty,\\
     a_{1+jp}&i\to+\infty
  \end{cases}
 \qquad (0\le j<q).
```

Require uniqueness modulo q-block shifts with lift correction, and transverse intersection of the indicated unstable and stable manifolds along this connection.

**Theorem.** Within this class, (1) determines the analytic symplectic germ of the collision map along the compact union of the two orbits up to reversal. In comparison the differences of (1) may be $`O_{n,C}(e^{-Cm})`$ for every $`C>0`$.

Thus there is a symplectic analytic conjugacy on neighborhoods, or an anti-symplectic one to the inverse. We do not claim global congruence of general tables. We do not require or assert the realizability of an exactly linearizable hyperbolic return. No one-excursion list, nor any separate center measurement, is required.

We use the following companion results and calculations by title:

* [P] *One trace splits the two excursions of a marked billiard polygon*, §§1–2, for the central word and readings. Its nonlinear inverse theorem would suffice when at least one saddle has a nonlinear term; the proof below treats both cases together.
* [O] *The one short wait inside a double Farey test*, §§2–8, for the transverse transfer, large chart method, action variation and sampling inequality.
* [M] *Matching two normal charts at a tangency of equal slopes*, §§2–4, for the word and two-chart extraction, not the tangent matching analysis.
* [F] *A single Farey sequence and the local normal form of a convex billiard*, Theorem 1, at the centers of (1).

### 2. What can be measured

In the notation of [O, §3] use a fixed sufficiently large common cut R and an excursion from time $`-Rq`$ to $`Rq+b`$, with shift $`2Rp+h`$. Write

```math
\begin{gathered}
 (X_0,Y_0)\mapsto(X_0 e^{-\Phi(I)},Y_0 e^{\Phi(I)}),\quad
 I=X_0Y_0,\quad \ell=\Phi(0)>0,\quad\mu=e^{-\ell},\quad
 \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds,\\
 (I/w,w)\mapsto(u,J/u),\qquad
         \log w=S_1(I,J),\quad \log(-u)=S_2(I,J),\quad S(0,0)=0 .
 \end{gathered}                                                      \tag{2}
```

These are the q-return and excursion respectively. Use the normal gauge $`S\mapsto S+g(I)-g(J)`$ to split all pure terms equally. Put

```math
\sigma=S_{12}(0,0)<0,\quad x=-e^{S_1(0,0)+S_2(0,0)},\quad
 y=\mu x,\quad a=x-y<0,\quad k=n-2R,\quad t=\mu^k,\quad \rho=kt .
```

For scaled excursion arguments $`I=tX,J=tY`$ the transfer to the next excursion uses

```math
\begin{aligned}
 G_e(Y)&=tY(\log(-Y)-1+e\ell)+(k+e)\Omega(tY),\\
 Y&=X',\qquad V_e(Y):=G_e'(Y)/t=S_2(tX,tY)+S_1(tX',tY'),\\
 \mathcal A_e&=G_e(Y)-S(tX,tY),\qquad
 \alpha=t S_1(tX,tY)\,dX. 
 \end{aligned}                                                       \tag{3}
```

Here $`k+e`$ is the wait in local returns and $`e=0,1`$. State differentiation of the action gives terminal minus initial $`\alpha`$. The formulas are analytic near the required actions through $`t=\rho=0`$ on replacing k by $`\rho/t`$.

There are two regular positions A and B with limiting pairs $`(x,y),(y,x)`$. The center $`(P,Q)`$ has the cyclic word AB and the inner word in (1) is

```math
C(AB)^m ,
```

where C has limiting pair $`(x,x)`$. Indeed, the threshold and translate argument of [M, §2] uses only uniqueness and hyperbolicity here: successive differences of the crossing indices after l excursions are floors or ceilings of $`l(n+m/(2m+1))`$. Thus no two of the m long waits are adjacent, and exactly one pair of short waits is adjacent. The convergence at all crossings of [O, §2] applies to give these boxes uniformly in m. The transfer equations in the boxes have unique solutions by simultaneous contraction in the matched variables Y, since at $`t=\rho=0`$ the middle derivatives are $`1/x`$ or $`1/y`$ and neighbor derivatives vanish. The sum of (3) is the centered negative length: subtract from the negative perimeter the step count times $`\beta(v)`$ and the excursion count times $`\beta'_+(v)/q`$, as in [P, §2], [O, (4)].

By continuity (1) gives the central lengths. Hence it gives $`\beta(v),\beta'_+(v)`$ and the central cost

```math
D_*=-L_{P,Q}-Q\beta(v)-2\beta'_+(v)/q=-t(x+y)+o(t).
```

This yields $`\mu,x,y`$ by rate and coefficient. For each sufficiently late retained n there is a unique hyperbolic central maximizing orbit by [P, §2]. Since $`Q(pn+h)-P(qn+b)=1`$, [F] applied at this center gives the whole analytic return exponent $`\phi`$ in canonical product $`J_c`$. The central trace has leading term $`1/(t^2xy\sigma^2)`$ by [P, (7)], so $`\sigma`$ is determined. The remaining two-jet data agree: the $`kt^2`$ coefficient of $`D_*`$ gives $`\Phi'(0)`$ with factor $`(x^2+y^2)/2`$, and the $`t^2`$ coefficient gives the common pure quadratic coefficient in S with factor $`-2(x^2+y^2)`$, after the known mixed term. The leading actions are stationary, so their shifts contribute only $`O(t^3(1+k)^2)`$ here.

Use the product coordinate z and known germs

```math
J_c=t^2\sigma z,\quad \lambda=e^{-\phi(J_c)},\qquad
 \mathcal W=D_*+\int_0^{J_c}\phi(j)\,dj,\quad
                     N_0=\mathcal W+J_c\log\lambda .                \tag{4}
```

### 3. Translated charts

Index the charts by i equal to A or B, and use $`i'`$ for the other index. Write $`(x_i,y_i)=(x,y),(y,x)`$ respectively; an outgoing wait in chart i tends in scaled action to $`y_i`$. For $`z=\xi\eta`$, write $`[f]_r`$ for the part of a series of mode r, i.e. exponent difference r in $`\xi,\eta`$. Use $`+,-`$ for all positive, respectively negative, modes, and $`\partial=\xi\partial_\xi-\eta\partial_\eta`$.

**Lemma 1.** On any fixed large bidisk centered at zero there are two analytic charts $`(X_i,Y_i)(\xi,\eta)`$ with

```math
\begin{aligned}
  &S_{12}(tX_i,tY_i)\,dX_i\wedge dY_i=\sigma\,d\xi\wedge d\eta,\\
  &[X_i]_1=\xi b_i(z),\qquad [Y_i]_{-1}=\eta b_i(z),\\
  &\mathcal N_i:(\xi,\eta)\mapsto(l_i\xi,\eta/l_i),\qquad
       l_i=t\Lambda_i(z),\quad l_A l_B=\lambda
 \end{aligned}                                                        \tag{5}
```

for the ordinary transfer to $`i'`$. The transfer is asserted on germs and up to half-radius on the initial $`\xi`$ and terminal $`\eta'`$ axes, with z the small solution of $`z=l_i(z)\xi\eta'`$. All charts and $`\Lambda_i`$ are analytic through $`t=\rho=0`$, where they are

```math
(x_i+\xi,y_i+\eta),\qquad \sigma y_i .
```

This is uniform over compact analytic interpolations preserving the displayed initial jets of $`\Phi,S`$.

**Proof.** Combine the bidisk norm of [O, Lemma 1] with the two-chart projection of [M, Lemma 1]. Explicitly, on a bidisk of radius R' use the norm
$`\sum |f_{ab}|(1+|a-b|)(R')^{a+b}`$. Impose $`[Y_i]_0=[X_{i'}]_0`$ and, for $`r>0`$,

```math
[Y_i]_r=l_i^r[X_{i'}]_r,\qquad [X_{i'}]_{-r}=l_i^r[Y_i]_{-r}.
```

The free variables are the two means of X, the modes $`[X_i]_{\ge2},[Y_i]_{\le-2}`$, and $`b_i,\Lambda_i`$. Put $`P_i=S_2(tX_i,tY_i),Q_i=S_1(tX_i,tY_i)`$ and $`B(X,Y)=\int_0^Y S_{12}(tX,tv)\,dv`$. For each i impose

```math
\begin{aligned}
 [V_e(Y_i)-P_i]_r&=l_i^r[Q_{i'}]_r &&(r\ge0),\\
 [V_e(X_{i'})-Q_{i'}]_{-r}&=l_i^r[P_i]_{-r} &&(r\ge2),\\
 [B(X_i,Y_i)\partial X_i]_0&=\sigma z .
 \end{aligned}                                                        \tag{6}
```

Use e for the wait from i. Divide the nonzero log modes by t. Analyticity follows by first shrinking the negative modes of Y geometrically, amplifying the positive ones reciprocally before taking the logarithm, then restoring the projected modes. The amplifications are absorbed by the $`l_i^r`$; for X use the opposite rescaling. This is precisely the log calculation in [O, Lemma 1], including on disks containing zeros of the limiting actions. The area pairing at mode zero is bounded in this norm.

At zero the means have separate nonzero log pivots, high modes give just $`-\sigma`$ times the corresponding free modes, then area determines $`b_i`$ near one by $`\sigma b_i^2 z=\sigma z`$. The first modes determine $`\Lambda_i`$ by $`\Lambda_i b_{i'}/y_i=\sigma b_i`$. These operations invert the derivative as well, since division by a fixed monomial on its image is bounded. This proves analytic solvability.

As germs at physical t the omitted log residual
$`E_i=V_e(Y_i)-P_i-Q_{i'}\circ\mathcal N_i`$
has only mode $`-1`$. The identity

```math
dY_i\wedge dE_i=t\big(S_{12}(tX_i,tY_i)dX_i\wedge dY_i
           -\mathcal N_i^*(S_{12}(tX_{i'},tY_{i'})dX_{i'}\wedge dY_{i'})\big)
```

has vanishing zero-mode density by (6), since the integrated area differentiates to the zero mode of the area density. Hence $`\partial_z[E_i\partial Y_i]_0=0`$; the constant is zero and $`[Y_i]_1=l_i\xi b_{i'}`$ forces $`E_i=0`$. After two steps the area density is invariant under a contracting normal multiplier, so is purely zero mode; this proves (5), with the product multiplier identified by canonical area. The compatibility on larger arguments follows analytically using $`z=l_i(z)\xi\eta'`$: the matched action stays near $`y_i`$. This proves the lemma. $`\square`$

For fixed z near zero impose $`X_A=X_B,Y_A=Y_B`$ at points

```math
C_A=(z/\eta_A,\eta_A),\qquad C_B=(\xi_B,z/\xi_B).
```

At $`t=\rho=0`$ they are

```math
C_A=(v,a),\quad C_B=(a,v),\quad v=z/a,            \tag{7}
```

where v now denotes a variable, not the rotation number. The matching Jacobian in $`\eta_A,\xi_B`$ is nonsingular near $`z=0`$. Take the disk in Lemma 1 large enough to contain these evaluations well inside half-radius.

**Lemma 2.** In addition to (4), the data determine, at each late retained n, the observable

```math
\mathcal V(z)=\mathcal L(\zeta(z))+J_c\log\zeta(z),\qquad
        \zeta(z)=\frac{\xi_A}{l_B\xi_B}.                              \tag{8}
```

Here $`\mathcal L`$ is the action of the extra passage defined below. Use positive z close to zero, so $`\zeta>0`$. The observables $`\mathcal W,\mathcal V`$ are invariant under transposition of S, also for the local interpolations.

**Proof.** Write $`\alpha=t^2\sigma\eta\,d\xi+dV_i`$ on each chart. After subtracting terminal minus initial V from (3), the ordinary transfer has action $`N_i(z)`$, since its differential is $`J_c\,d\log l_i`$. By the central value, $`N_A+N_B=N_0`$. Since $`\zeta`$ has a simple zero, set

```math
\mathcal L(\zeta)=N_B(z)+V_A(C_A)-V_B(C_B),\qquad
                    d\mathcal L=-t^2\sigma z\,d\log\zeta .
```

Closing from $`C_B`$ to $`C_A`$ uses m two-step passages starting in B followed by a last B to A step. Thus

```math
\zeta=\lambda(z(\zeta))^m,\qquad
         \text{total centered cost}=\mathcal L(\zeta)+mN_0(z(\zeta)).
```

For large m the solution near zero gives the measured orbit by (5) and the uniform uniqueness in §2: the two outer coordinates stay bounded and all intermediate coordinates are $`O(t)`$. This works also as a local stationary word for interpolations.

Exactly as in [M, §4], putting $`v_m=\lambda(0)^m`$, the solution has the form $`\zeta=v_m T(v_m,mv_m)`$ with T analytic and $`T(s,0)=1`$, by factoring $`\log(\lambda(z(\zeta))/\lambda(0))`$ by $`\zeta`$. The cost minus $`mD_*`$ is analytic in the same pair; the first differing total degree would give $`v_m^j`$ times a nonzero polynomial in m, impossible under (1)'s precision. Setting the second variable to zero recovers $`\mathcal L`$, and its differential then gives $`z(\zeta)`$. This proves (8); equality extends on the common small positive z interval, by choosing logarithms there. Reversing the word preserves the local stationary costs and central exponent by swapping the action arguments and inverting the transfers, as in [O, §5]. This also proves transposition invariance. $`\square`$

### 4. The half mode

We compute derivatives on compact interpolations. Letters P,Q now denote graph perturbations, not markings. For a perturbation with first nonzero term P homogeneous of degree j at least three, put

```math
p(\xi,\eta)=P(x+\xi,y+\eta),\qquad p_B=P(y+\xi,x+\eta).
```

This p is not the numerator of v. For a series f define

```math
f_L=[f]_++[f]_0/2,\quad f_R=[f]_-+[f]_0/2,\qquad
 A_f=(f_L)_\xi,\quad B_f=(f_L)_\eta,\quad
 C_f=(f_R)_\xi,\quad D_f=(f_R)_\eta .
```

For a second direction with leading homogeneous term Q of degree $`l\ge3`$, use q and $`q_B`$ in the same way. Write $`D_P,D_Q`$ for parameter derivatives along the full directions. All limits are for $`t\to0,\rho=kt\to0`$; when a Laurent point is used, z is fixed small and positive.

For symmetric P the first responses are

```math
\begin{aligned}
 t^{-j} D_P\mathcal W &\longrightarrow -2[p]_0,\\
 t^{-j} D_P\mathcal V &\longrightarrow -[p]_0+([p]_+-[p]_-)(v,a).
 \end{aligned}                                                      \tag{9}
```

For skew P,Q define

```math
F=-B_q,\quad G=-C_q,\qquad H=p_\xi F+p_\eta G,\qquad
                         s=\frac{(F+G)(v,a)}{a-v}.
```

We claim

```math
\begin{aligned}
 \sigma t^{2-j-l}D_QD_P\mathcal W&\longrightarrow -2[H]_0,\\
 \sigma t^{2-j-l}D_QD_P\mathcal V&\longrightarrow
 -[H]_0+([H]_+-[H]_-)(v,a)+s\,\partial([p]_+-[p]_-)(v,a).
 \end{aligned}                                                      \tag{10}
```

A variation of $`\Phi`$ starting in order r costs $`O((1+k)t^{r+1})`$ in either first response before scaling. At $`z=0`$ the $`\mathcal W`$ response to $`g I^r+O(I^{r+1})`$ in the exponent is

```math
\frac{k t^{r+1}}{r+1}\{g(x^{r+1}+y^{r+1})+o(1)\}.   \tag{11}
```

**Proof.** For a scalar parameter $`\epsilon`$, use the one-form on the total chart

```math
\alpha=t^2\sigma\eta\,d\xi+dV_i+R_i\,d\epsilon .
```

Let $`-f_i`$ be the direct partial derivative of the transfer action (3), evaluated on the chart. Thus for $`D_P`$, $`f_i=\dot S(tX_i,tY_i)`$ using the partial dot. For an exponent variation $`f_i=-(k+e)\dot\Omega(tY_i)`$, on the matched coordinate. In the latter case use the analytic extension in the bidisk; there is no log in the direct variation. The state-differential calculation of [O, (13)] gives

```math
\delta N_i-J_c\delta\log l_i
                    =R_{i'}\circ\mathcal N_i-R_i-f_i .
```

Consequently at fixed z,

```math
\begin{aligned}
  \delta\mathcal W&=-[f_A]_0-[f_B]_0,\\
  \delta\mathcal V&=-[f_B]_0+
            (R_B-[R_B]_0)(C_B)-(R_A-[R_A]_0)(C_A).                  \tag{12}
 \end{aligned}
```

Indeed the variation of $`V_A(C_A)-V_B(C_B)`$ is
$`J_c\delta\log(\xi_B/\xi_A)+R_B(C_B)-R_A(C_A)`$, canceling the log terms by (8). The nonzero modes of $`R_i`$ equal $`-[f_i]_+`$ up to operators of norm $`O(t)`$ on $`(f_A,f_B)`$. For positive mode r solve
$`[R_i]_r=l_i^r[R_{i'}]_r-[f_i]_r`$ over two steps; for negative modes transport backwards. The estimates also hold for derivatives of the error operators with respect to the bounded $`\Lambda_i`$ on smaller bidisks. This proves the exponent bounds including (11), and gives (9) because $`p_B=p^\top`$ for symmetric P, where transpose exchanges $`\xi,\eta`$.

The chart derivatives on A satisfy

```math
\sigma t^{2-l}D_Q(X_A,Y_A)\longrightarrow (F,G),
                  \qquad D_Q\Lambda_i=O(t^{l-2}).
```

Indeed the direct changes in the divided equations and area are $`O(t^{l-2})`$, so the implicit function proof gives this order in norm. The small modes, i.e. negative X and positive Y, and the means gain a further t as in [O, (15)]: in the zero log mode any dependence on a strictly negative Y mode requires a positive mode, and the direct changes in graph gradients are $`O(t^{l-1})`$. The limiting changes of X and Y thus have only strictly positive and strictly negative modes respectively. Area differentiation gives divergence $`-q_{\xi\eta}`$ for these scaled changes. Its zero mode is shared equally because the first modes in (5) have the same factor, giving exactly $`(-B_q,-C_q)`$. In contrast to the one-chart calculation, a skew polynomial translated to $`(x,y)`$ need not have zero diagonal coefficients.

On B the limiting changes are $`(-G^\top,-F^\top)`$ since $`q_B=-q^\top`$. Hence the scaled derivatives of $`f_A,f_B`$ for the first variation in P give $`H,H^\top`$. The endpoint changes at fixed z are also $`O(t^{l-2})`$, so the error operators above disappear in the scaled limit including their differentiated evaluations. Write the scaled limiting log changes of the two $`\xi`$'s as $`s_A,s_B`$, using log absolute values. By matching the actions at (7),

```math
v s_A-a s_B=-F(v,a)-G(v,a),\qquad
      -a s_A+v s_B=-F(v,a)-G(v,a).
```

Thus $`s_A=s_B=s`$. The two endpoint terms in (12) before differentiation use $`p_+(C_A)-(p_B)_+(C_B)`$ at leading order, with subscripts denoting strict projections. As $`p_B=-p^\top`$, differentiation of the endpoints gives exactly the last term of (10). This proves the claims. $`\square`$

### 5. A polynomial obstruction

From now on P,Q are nonzero homogeneous skew polynomials without pure terms, of degrees j and l respectively. Let U be symmetric homogeneous of degree $`D=j+l-2`$, possibly zero, and $`U^*=U(x+\xi,y+\eta)`$.

**Lemma 3.** The two polynomial or rational identities

```math
\begin{aligned}
             [U^*+H]_0&=0,\\
  ([U^*+H]_+-[U^*+H]_-)(v,a)+s\,\partial([p]_+-[p]_-)(v,a)&=0
 \end{aligned}                                                        \tag{13}
```

cannot both hold identically in v with $`z=av`$.

**Proof, first reduction.** Write $`P_{\alpha,\beta}(x,y)`$ for the coefficient of $`\xi^\alpha\eta^\beta`$ in p, and likewise for other polynomials. Let b,c be the largest smaller exponents in P and Q respectively. They are positive, with $`j\ge2b+1,\ l\ge2c+1`$. Write $`d=b+c,\ h=d-1`$. In nonzero divided derivatives the smaller index cannot exceed the corresponding b or c.

By the first equation of (13),

```math
U_{i,i}=\mathcal B_i:=
 \sum_{\substack{\alpha+r=\beta+s'=i+1\\ \alpha,\beta,r,s'\ge1}}
 \min(\alpha,\beta)\min(r,s') P_{\alpha,\beta} Q_{r,s'}                \tag{14}
```

at the indicated $`(x,y)`$. The mode-zero products in H use opposite modes, differentiating the smaller exponent. When both derivatives are diagonal the two halves sum to one. For $`i\ge h`$ these identities hold as polynomials on the entire plane. Indeed as in [O, (17)],

```math
\partial_{xy}\mathcal B_i=(i+1)^2\mathcal B_{i+1}
           -(i+1)\sum_{r+s'=i+2,\ r,s'\ge1} r s' P_{r,r} Q_{s',s'}.
```

The sum is empty of nonzero terms for $`i\ge h`$. Descend in i from the trivial high orders. At each step the discrepancy is symmetric homogeneous, with vanishing mixed derivative, and zero at $`(x,y)`$. Since x and y have the same strict sign, it vanishes everywhere.

Let $`g_p=p_\xi(v,a)=-p_\eta(v,a)`$, a constant times $`(x+v)^{j-1}`$, since $`y+a=x`$ and P is skew. Write $`g_q`$ similarly. Define

```math
E_p=aD_p-v C_p,\qquad E_q=aD_q-v C_q,\qquad
        K=[U^*-C_p B_q-B_p C_q]_-+[D_p C_q]_0 .                      \tag{15}
```

Here and in the next identity evaluate endpoint expressions at $`(v,a)`$ after the projections. In H the terms $`-A_p B_q`$ and $`-D_p C_q`$ have only nonnegative and nonpositive modes respectively. Therefore
$`[U^*+H]_-=K-D_p C_q`$. Moreover

```math
\begin{aligned}
 \partial([p]_+-[p]_-)&=(a+v)g_p+2E_p,\\
 H&=g_p(g_q+D_q+C_q),\qquad (a-v)s=g_q+D_q-C_q .
 \end{aligned}
```

Use the zero-mode equation of (13) and multiply the second equation by $`(a-v)/2`$. This gives

```math
\begin{aligned}
 (a-v)K(v,a)={}&\tfrac12(a-v)U(x+v,x+v)
          +a g_p g_q+g_p E_q+g_q E_p\\
        &\quad +aD_p D_q-vD_p C_q-v C_p D_q+v C_p C_q .              \tag{16}
 \end{aligned}
```

The crucial feature is that the degree of K in v is at most h.

### 6. Comparing the top coefficients

We continue the proof of Lemma 3. Consider $`\xi^i\eta^{i+k'}`$ for $`i\ge h,\ k'>0`$. For

```math
\alpha+r=i+1,\qquad \beta+s'=i+1+k'
```

the weight of $`P_{\alpha,\beta}Q_{r,s'}`$ in $`U_{i,i+k'}`$ obtained from (14) is

```math
W=\frac{i+1+k'}{i+1}\,
   \mathbb E\big[\min(A',\alpha)\min(R',r)\big],                     \tag{17}
```

where $`A',R'`$ count the two colors in a uniform sample of $`i+1`$ balls without replacement from $`\beta,s'`$ balls. This is the y derivative of order $`k'`$ divided by $`k'!\binom{i+k'}{k'}`$, since the numerator weights are $`\binom{\beta}{A'}\binom{s'}{R'}`$. If an index is zero the weight vanishes.

If $`\alpha>\beta`$, then $`A'\le\beta,\ R'\ge r`$, so $`W=\beta r`$, exactly the weight subtracted in $`B_p C_q`$. Likewise $`r>s'`$ cancels with $`C_p B_q`$. Hence only $`\alpha\le\beta,\ r\le s'`$ remain. They require

```math
i=h,\qquad \alpha=b,\quad r=c .
```

The zero-mode product $`[D_p C_q]_0`$ in (15) uses two diagonal terms and similarly cannot contribute with $`i>h`$. Thus $`\deg_v K(v,a)\le h`$, as claimed.

The degrees in v of $`D_p,C_p`$ are at most $`b,b-1`$ respectively, by the same smaller-exponent bound. In fact $`\deg E_p=b`$: the coefficient of $`v^b`$ is

```math
\sum_{\beta>b}(\beta-b)a^\beta P_{b,\beta}(x,y).
```

Only the monomial $`X^bY^{j-b}`$ can contribute to these derivatives. It occurs with nonzero coefficient by skew symmetry, and all its contributions have the same sign because $`a,y<0`$. The result for q similarly gives degree c.

Now $`D\ge2d`$. The degree $`D+1`$ in (16) first forces $`U(1,1)=0`$, and degree D then forces $`g_p g_q=0`$: the last four terms have degree at most d, and $`j-1+c,\ l-1+b<D`$. If just one, say $`g_q`$, were nonzero, the term $`g_q E_p`$ of degree $`l-1+b>d`$ could not cancel. Hence both vanish.

It remains to compare degree d. Move the left side of (16) to the right, so that we **add** the coefficient of $`v^h`$ in K. For each

```math
\beta\ge b,\qquad s'\ge c
```

consider the common factor
$`a^{\beta+s'-1}P_{b,\beta}Q_{c,s'}`$.
Put $`\theta=1`$ for $`\beta>b`$ and $`1/2`$ for equality, and $`\psi=1`$ for $`s'>c`$ and $`1/2`$ for equality. The last four terms of (16) give the weight

```math
\theta\psi(\beta s'-\beta c-bs').
```

Indeed $`v C_p C_q`$ has degree below d. In K when $`\beta=b,\ s'>c`$, the weight in (17) is $`bc`$ and $`B_p C_q`$ subtracts half, leaving $`bc/2`$. The other single equality is the same. Two equalities give just the diagonal product in (15), of weight $`bc/4`$. Therefore **all** equality terms cancel.

For $`\beta>b,\ s'>c`$, the resulting weight is

```math
W-bc+(\beta-b)(s'-c)>0 .
```

In fact $`W>bc`$ by [O, (19)–(20)]. To recall why, the product inside (17) now equals $`\min(cA',bR')=bR'-d(R'-c)_+`$. Thus

```math
W=bs'-ds'\,\mathbb E(1-c/(1+Z))_+ ,
```

where Z counts second-color balls among $`d-1`$ drawn from $`\beta,s'-1`$, by biasing by one sampled second-color ball. At $`\beta=b`$ one gets $`W=bc`$. Adding first-color balls can only reduce the expectation by the random-order coupling. Already the first addition strictly decreases it: $`Z=c`$ had positive probability and a sampled second-color ball can be displaced.

Finally in the strict range all nonzero common factors have one sign: only $`X^bY^{j-b}`$ and $`X^cY^{l-c}`$ contribute, with powers of y and a of fixed total degree. At least one such factor is nonzero. This contradicts (16), proving Lemma 3. $`\square`$

### 7. Identification

Write $`S=W+\Delta,\ \widetilde S=\widetilde W+\widetilde\Delta`$, separating symmetric and skew parts. Skew terms have no pure monomials and start in order at least three. Let

```math
P_0=(\Delta+\widetilde\Delta)/2,\qquad
         Q_0=(\Delta-\widetilde\Delta)/2 .
```

Use the following three orders, assigning infinity to a missing discrepancy:
* the first degree of $`W-\widetilde W`$;
* one plus the first order of $`\Phi-\widetilde\Phi`$;
* $`j+l-2`$ when $`P_0,Q_0`$ both have nonzero leading homogeneous terms P,Q of degrees j,l, respectively.

If the minimum r is finite, compare (4) and (8) along separate interpolations of the exponent, the symmetric part and finally the skew part. In the last comparison use the square
$`\widetilde W+\gamma P_0+\epsilon Q_0`$, $`-1\le\gamma,\epsilon\le1`$, at the second exponent. As in [O, §8], by simultaneous sign reversal the difference of the two readings at $`(1,1)`$ and $`(1,-1)`$ equals half the integral of their mixed derivative over the square. This term vanishes if either direction vanishes. Thus the symmetric and skew changes each cost $`O(t^r)`$ by (9)–(10), also at $`z=0`$ for $`\mathcal W`$. If the exponent attains the minimum, (11) applied to the central cost gives an uncanceled nonzero multiple of $`kt^r`$, impossible. Otherwise all exponent changes cost $`o(t^r)`$.

If the mixed term is absent at order r, let U be the symmetric discrepancy at that degree. By (9), $`[U^*]_0=0`$, so $`U=0`$ by descending in the diagonal divided derivatives as in (14) with zero right side, starting at the highest index. This is impossible. Otherwise let U be $`\sigma/2`$ times the symmetric discrepancy at that order, allowing zero. Multiply the two differences by $`\sigma/(2t^r)`$ and pass to the limit. Equations (9) and (10) give precisely (13), after using its first equation in its second. This contradicts Lemma 3.

Hence both analytic exponents are equal and the graphs coincide up to transpose. As in [O, §8], identify the periodic charts, allowing the reversing switch if required, and transport along the finite excursion. Equality of the graph is the compatibility at the other end. This proves the theorem. $`\square`$
