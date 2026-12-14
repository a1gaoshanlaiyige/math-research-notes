# The one short wait inside a double Farey test

**导读。** 对一个标号，只量周长最大的多边形。先取一串逼近给定有理转数的右邻居，再在每个邻居右边做同样的事。外层每圈只有一次远行。内层绕许多圈，每圈仍然只出去一次，唯有一圈提前回来。下面把这一次短等待读成一个解析函数。它补出中心轨道正规形看不到的符号信息，最终要用到的是一次不放回抽样的严格不等式。在连接横截的条件下，不必假设周期轨道附近有任何非线性。本文是候选证明，未经同行评议。

## 1. Data and claim

Consider a bounded planar strictly convex billiard with regular real analytic boundary. Denote the greatest perimeter with winding $`P`$ in $`Q`$ steps by $`L_{P,Q}`$, using increments in $`[0,1]`$ in a positive boundary parameter of period one. Set $`\beta(P/Q)=-L_{P,Q}/Q`$, with its continuous convex extension. Fix a reduced $`v=p/q\in(0,1)`$, and form

```math
0<b<q,\quad pb\equiv-1\pmod q,\quad h=(1+pb)/q,\qquad
 P=pn+h,\quad Q=qn+b.
```

For any unbounded set of positive integers $`n`$, and for each of them any unbounded set of positive integers $`m`$, use just

```math
L_{(m+1)P-p,\,(m+1)Q-q}.                         \tag{1}
```

Thus $`qP-pQ=1`$, and the inner sequence also uses right Farey neighbors since $`P(Q-q)\equiv-1\bmod Q`$. The two levels are essential to our argument. No length at the centers themselves is requested.

**Theorem.** Suppose the maximizing orbit at $`v`$ is unique up to cycling and hyperbolic, and the increasing minimizing connection is unique modulo time and lift, and transverse, as specified below. Within this class the data (1) determine the real analytic symplectic germ of the collision map along the compact union of these two orbits up to overall reversal. In a comparison it suffices that the differences in (1) are $`O_{n,C}(e^{-Cm})`$ for every $`C>0`$ on the indicated inner sequences.

Here the identification conjugates the maps symplectically, or one to the inverse of the other anti-symplectically. We do not conclude global congruence of general tables. There is no restriction on the normal form coefficients beyond hyperbolicity; we make no assertion as to which billiards have exactly linear normal form.

We use the following companion manuscripts from this program:

* [W] *The winding factor in the marked length spectrum of a convex billiard*, §2, and [P] *The prefactor in the marked length spectrum of a convex billiard*, §2, for ordering, pinned actions and connections.
* [F] *A single Farey sequence and the local normal form of a convex billiard*, Theorem 1, for recovery of the analytic exponent at a unique hyperbolic maximizer from its right neighbors, with the errors just specified.
* [D] *A double Farey test for analytic billiards, even at a linear saddle*, §§2–6. We use its one-excursion localization and observables, the finite normal-chart equations and the polynomial identity (18) there. The proof below extends those equations to a large scaled chart. [C] *Recovering a whole chain of saddle connections from maximal marked lengths*, §8 supplies final chart transport.

[D] uses also centers with **two** excursions. Here we replace that family by an extra observable already present in (1). Unlike the proof in *Moving the multiplier at a fixed diagonal of a billiard excursion*, we do not vary a nonlinear exponent as a second independent parameter.

## 2. The word at the inner level

Index the lifted periodic sites in increasing order by $`a_j`$, with $`a_{j+q}=a_j+1`$ and one step advancing $`p`$ indices. In gap zero a connection minimizes the excess negative chord length, subtracting $`q\beta(v)`$ per block of $`q`$ steps, between the limiting phases

```math
z_{iq+l}-ip\longrightarrow a_{lp}\quad(i\to-\infty),\qquad
 z_{iq+l}-ip\longrightarrow a_{1+lp}\quad(i\to+\infty),\qquad
 0\le l<q.
```

Equivalently subtract also the telescoping term in [P, (7)] to work with nonnegative summands. The minimum is attained, with strictly increasing block positions. We require uniqueness modulo $`z_i\mapsto z_{i+q}-p`$; the other gaps are equivalent by shifts. Transversality means transverse intersection of the indicated unstable and stable manifolds along the connection. It concerns only the minimizing connection.

Choose its representative and a threshold strictly between $`z_{-q}+p`$ and $`z_0`$. Fix a sufficiently large integer $`R`$, using the same $`R`$ in the comparison. One excursion consists of the steps from time $`-Rq`$ to $`Rq+b`$, with site correction $`2Rp+h`$. Write

```math
k=n-2R,\qquad D=m+1 .
```

**Claim.** Uniformly as $`n\to\infty`$, for arbitrary $`m\ge1`$, every maximizing polygon in (1) makes $`D`$ excursions near the chosen one. The intervening waits in local $`q`$-returns have length $`k`$ except for one wait of length $`k-1`$.

To see this, lift the periodic polygon to $`u_l`$ and set

```math
v'=\frac{DP-p}{DQ-q},\qquad
        w_{i,j}=u_{iq+jb}-ip-jh.
```

It is strictly increasing in $`i`$, by the translate ordering of [W, §2] and $`qv'-p>0`$. Moreover

```math
w_{i+n-1,j+1}<w_{i,j}<w_{i+n,j+1}
```

since $`(Q-q)v'-(P-p)=(1-D)/(DQ-q)`$, $`Qv'-P=1/(DQ-q)`$. Write $`M_j`$ for the first i reaching the threshold. Then $`M_{j+1}-M_j=n-1`$ or $`n`$, and $`M_{j+D}=M_j+Dn-1`$ by periodicity. The centers at $`qM_j+jb`$ therefore give the asserted waits on subtracting the excursion time.

For completeness, convergence at **all** these cuts follows without bounding the number of excursions. Center at any such crossing, subtract the designated shift $`pM_j+jh`$, and pass to a subsequential limit on finite windows. It exists by bounded increments. Every finite segment minimizes with fixed ends, since the periods go to infinity and finite pinned costs are continuous. Steps stay interior by [W, §2]. Block positions with p removed are nondecreasing and bounded: over every fixed number of blocks the total limiting advance is at most one by the same ordering. Their two limiting tails are periodic minimizers of type $`(p,q)`$. Indeed limit translates are periodic by convergence at each phase, and minimize on every finite segment; any strictly better periodic cost would beat them on long segments by splicing a periodic competitor using bounded end pieces. For the splice one may allow any sufficiently large fixed number of blocks at each end, since $`0<p<q`$ and only bounded position adjustments are needed.

If the two block limits are $`a_i,a_l`$, then $`l\le i+1`$: in the limiting path any shift by $`Nq+b`$ minus $`Np+h`$, for each fixed positive N, is nonincreasing in the comparison with the original path, since $`(Nq+b)v-(Np+h)=-1/q`$. First send N to infinity, then the starting block to minus infinity, obtaining $`a_{l-1}\le a_i`$. Hence the threshold forces exactly the prescribed phases. The limit minimizes the infinite cost: compare large segments in the nonnegative normalization with any fixed finite block path between those periodic phases, filling with periodic blocks and one joining block at either end of vanishing corrected cost, as in [P, §2]. It is therefore the prescribed connection; the strict threshold fixes its translate. This proves uniform convergence by subsequences. Between cuts the block positions stay between their endpoints. Pinned uniqueness near the periodic sites then puts the whole waiting segment in the local chart for R large and n large, as in [C, §2].

## 3. Excursion graphs and the central observables

Use the normal form and the transverse graph of [D, §§2–3]:

```math
\begin{aligned}
   (X_0,Y_0)&\longmapsto (X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\quad I=X_0Y_0,\quad
       \ell=\Phi(0)>0,\quad\mu=e^{-\ell},\\
   (I/w,w)&\longmapsto(u,J'/u),\qquad
       \log w=S_1(I,J'),\quad \log(-u)=S_2(I,J'),\quad S(0,0)=0 .
 \end{aligned}                                                        \tag{2}
```

The first line is the $`q`$-step map and the second the excursion. Fix the normal gauge by splitting the pure terms of the analytic S equally, using the freedom $`S\mapsto S+g(I)-g(J')`$. Put

```math
t=\mu^k,\quad \rho=kt,\quad
     a=-\exp(S_1(0,0)+S_2(0,0)),\quad \tau=S_{12}(0,0)<0,\qquad
     \delta=a(\mu^{-1}-1)<0 .
```

In local calculations $`t,\rho`$ can be independent. Write

```math
\begin{aligned}
 V_e(y)&=\log(-y)+e\ell+(\rho/t+e)(\Phi(ty)-\ell),\\
 G_e(y)&=ty(\log(-y)-1+e\ell)+(\rho/t+e)\int_0^{ty}(\Phi(s)-\ell)\,ds ,
 \end{aligned}
```

so $`G_e'=t V_e`$; the apparent singularities in t are removable. Use $`x=I/t,\ y=J'/t`$ at an excursion. The transfer to the next excursion across a wait of length $`k+e`$ is

```math
(x,y)\mapsto(y,z'),\qquad
       V_e(y)= S_2(tx,ty)+S_1(ty,tz'),\qquad
       \omega=t^2 S_{12}(tx,ty)\,dx\wedge dy .                       \tag{3}
```

The transfer action is $`G_e(y)-S(tx,ty)`$. Its sum is the centered negative length

```math
-L_{DP-p,DQ-q}-(DQ-q)\beta(v)-D\beta'_+(v)/q                  \tag{4}
```

for the physical word. This uses the same primitive telescope as [D, (5)]; its constants per return and per excursion are fixed already by the single-excursion word, independently of D. The matching relation in (2) gives $`y\sim a\mu^e`$ for each wait, uniformly by §2 (first bound $`ty=O(e^{-\ell k/2})`$). Solutions of (3) in fixed small boxes there are unique for any cyclic word: solve for the middle variable in each equation with its neighbors fixed, obtaining a simultaneous contraction in the supremum norm for small $`t,\rho`$, since the middle derivatives tend to $`1/(a\mu^e)`$ and the others are $`O(t)`$.

The observables of [D, §3] for its first family are available. Indeed (1) gives $`\beta(P/Q)`$ by continuity, hence $`\beta(v),\beta'_+(v)`$, and [F] gives $`\Phi`$ from the centers. The centered negative length $`D_0`$ at a center is asymptotic to $`-at`$. Each sufficiently late center has a unique hyperbolic maximizer. Its full exponent $`\phi(J)`$ as a function of canonical product J is given by [F] applied to (1); its contracting multiplier is asymptotic to $`t\tau a`$. Thus both $`a,\tau`$ agree in the comparison, and the two-jets agree by [D, §3] (the first differing diagonal term would change the stationary value of the central word at its leading order). Write

```math
J=t^2\tau\zeta,\qquad
      \mathcal W(\zeta)=D_0+\int_0^J\phi(s)\,ds,\qquad
      \lambda(\zeta)=e^{-\phi(J)},\qquad
      N(\zeta)=\mathcal W(\zeta)-J\phi(J).                           \tag{5}
```

These are known germs at each retained large n. We next extract another germ from (1).

## 4. A large chart for the normal wait

At an excursion use

```math
(x,y)=(X(\xi,\eta),Y(\xi,\eta)),\qquad \zeta=\xi\eta .
```

Subscripts $`r\in\mathbb Z`$ in square brackets select the monomials $`\xi^i\eta^j`$ of mode $`i-j=r`$; signs $`+,-`$ select all strictly positive or strictly negative modes. Write $`D_*=\xi\partial_\xi-\eta\partial_\eta`$.

**Lemma 1.** For every fixed sufficiently large radius A, the scaled chart can be chosen analytic on the bidisk of radius A, for $`t,\rho`$ sufficiently small depending on A. It has $`[X]_1=\xi`$, area $`t^2\tau\,d\xi\wedge d\eta`$, and normalizes the ordinary transfer ($`e=0`$) to

```math
\mathcal N:(\xi,\eta)\mapsto(\lambda(\zeta)\xi,\eta/\lambda(\zeta)),
      \qquad \lambda=t\Lambda(\zeta).
```

This identity holds on a germ and, in particular, along ordinary steps with bounded initial $`\xi`$ and terminal $`\eta`$ of modulus at most $`A/2`$, using the small solution for $`\zeta`$. The functions $`X,Y,\Lambda`$ depend analytically on $`t,\rho`$ through zero and tend to $`a+\xi,a+\eta,\tau a`$, respectively. This holds uniformly for compact finite-dimensional analytic interpolations of S preserving its two-jet.

**Proof.** The difference from [D, Lemma 2] is the radius. Use the Banach algebra with norm

```math
\|f\|=\sum_{i,j\ge0}(1+|i-j|)|f_{ij}|A^{i+j}.
```

It is submultiplicative, and all mode projections have norm at most one. Use as unknowns $`D=[X]_0=[Y]_0,\ [X]_{\ge2},\ [Y]_-,\ \Lambda`$ (D is local to this proof). For $`r\ge1`$ prescribe

```math
[Y]_r=(t\Lambda)^r[X]_r,\qquad
              [X]_{-r}=(t\Lambda)^r[Y]_{-r}.                        \tag{6}
```

Positive powers of $`t\Lambda`$ act by absolutely convergent sums. Put $`P_0=S_2(tX,tY), Q_0=S_1(tX,tY)`$. The remaining equations used are

```math
\begin{aligned}
 [V_0(Y)-P_0]_r&=(t\Lambda)^r[Q_0]_r             &&(r\ge0),\\
 [V_0(X)-Q_0]_{-r}&=(t\Lambda)^r[P_0]_{-r}        &&(r\ge2),\\
 [B(X,Y)D_*X]_0&=\tau\zeta,\quad
       B(x,y)=\int_0^y S_{12}(tx,tv)\,dv .
 \end{aligned}                                                        \tag{7}
```

The last equation is the integrated zero mode of area: differentiation in $`\zeta`$ gives the zero mode of the Jacobian of $`(X,B(X,Y))`$. This follows on monomials, since for $`i+p=j+q=n`$ one has $`iq-jp=n(i-j)`$. The bilinear map $`(f,g)\mapsto[fD_*g]_0`$ is bounded in our norm.

Use the first two lines at nonzero modes after division by t. All equations are analytic near the displayed limiting chart, **even if the bidisk contains a zero of $`a+\eta`$**. In fact for the nonnegative modes of $`V_0(Y)`$ first replace $`(\xi,\eta)`$ by $`(\xi/\epsilon,\epsilon\eta)`$ for small fixed positive $`\epsilon`$. By (6) the positive modes then have the small factors $`(t\Lambda/\epsilon)^r`$, and the negative ones have $`\epsilon^r`$. This gives Y close to a in norm, so its logarithm with the indicated sign is analytic there. Recover the required modes by multiplying by $`\epsilon^r`$, $`r\ge0`$. Use the opposite rescaling for X. These operations agree as germs with the original expressions. At $`t=0`$ the nonzero modes required for the division vanish identically for the respective projections; this holds also at nonzero small $`\rho`$. The other compositions use only $`tX,tY`$ and are regular.

At $`t=\rho=0`$ the equations are triangular. The zero mode determines D by $`\log(-D)=\log(-a)`$. For $`r\ge2`$ the divided equations give $`-\tau[X]_r=0,\ -\tau[Y]_{-r}=0`$, and the positive first mode gives $`\Lambda/D=\tau`$. In fact the first-order positive contribution of the logarithm uses only $`[Y]_1=t\Lambda\xi`$ and the zero mode. Finally the last line with those solutions gives $`\tau\xi[Y]_{-1}=\tau\zeta`$. The derivative thus has a bounded inverse (all shifts by one fixed monomial on the indicated subspaces are bounded in both directions). The analytic implicit function theorem applies.

These are precisely the projected normal-chart equations used in [D, Lemma 2], with its area equation integrated. For fixed small positive t the genuine formal chart exists there. Its constant and linear terms are close to the displayed ones, and degree by degree the projected system has an invertible linear problem above degree one, as in that lemma. Equivalently our derivative and its inverse preserve the jet filtration with $`\xi\Lambda`$ counted as one degree higher than $`\Lambda`$, and the area equation through the matching degree after removing one factor. The solution therefore has the genuine formal jets. Thus full area and transfer compatibility hold near zero. The area identity extends over the whole bidisk. For the transfer, write $`\xi_0,\eta_1`$ for initial stable and terminal unstable coordinates, respectively, and solve

```math
\zeta=t\Lambda(\zeta)\xi_0\eta_1,\qquad
         \eta_0=t\Lambda(\zeta)\eta_1,\quad
         \xi_1=t\Lambda(\zeta)\xi_0 .
```

For the asserted range, $`\zeta=O(t)`$ and the matched variable $`Y(\xi_0,\eta_0)=X(\xi_1,\eta_1)`$ stays near a. Thus both transfer identities continue analytically in these two arguments. On smaller closed bidisks the chart is injective by first derivative closeness to translation. Compact interpolations are handled by a finite cover. This proves the lemma.

## 5. The observable of the short wait

Choose $`A>8(1+|a|+|\delta|)`$, increasing it if needed. The physical one-form for (3) may be taken to be $`\alpha=t S_1(tx,ty)\,dx`$; its exterior derivative is $`-\omega`$. On each transfer the terminal minus initial form is the differential of $`G_e(y)-S(tx,ty)`$. In the normal chart choose a primitive U so that

```math
\alpha=t^2\tau\eta\,d\xi+dU .
```

Subtract terminal minus initial U from the transfer action. On ordinary steps this corrected action is $`N(\zeta)`$ of (5): its differential is $`J\,d\log\lambda`$, and its value at the center is $`D_0`$. This holds also on the continued ordinary steps of Lemma 1.

For an independent small parameter u take the initial and terminal points of the short transfer in chart coordinates as

```math
A_-=(u c_+,c_-),\qquad A_+=(c_+,u c_-),\qquad \zeta=u c_+c_- .
```

Determine $`c_+,c_-`$ by the two short-wait equations

```math
\begin{aligned}
  Y(A_-)&=X(A_+)=w,\\
  V_{-1}(w)&=S_2(tX(A_-),tw)+S_1(tw,tY(A_+)).
 \end{aligned}                                                        \tag{8}
```

At $`t=\rho=0`$ these simply impose $`a+c_-=a+c_+=a/\mu`$; thus $`c_-=c_+=\delta`$, and both functions are analytic by the implicit function theorem. Denote by $`L(u)`$ the corrected action of this one transfer on (8):

```math
L(u)=G_{-1}(w)-S(tX(A_-),tw)+U(A_-)-U(A_+).               \tag{9}
```

The dependence on $`t,\rho`$ is understood. In particular $`dL=-J\,d\log u`$ at fixed table, by the initial and terminal forms. The right hand side is regular at zero.

**Lemma 2.** At every sufficiently large retained n the germ $`L(u)`$ is determined by (1).

Indeed close by $`m`$ ordinary steps from $`A_+`$ to $`A_-`$. The equation and total cost are

```math
u=\lambda(uc_+c_-)^m,\qquad
     L(u)+m N(uc_+c_-).                                                   \tag{10}
```

For large m use the solution near zero. With that solution all intermediate chart points are in the range of Lemma 1; the ordinary matched variables are near a and the exceptional one near $`a/\mu`$. Thus (3), §2 and uniqueness in §3 identify (10) with (4). The same closing calculation applies to interpolated S for the local stationary word.

At fixed n write $`\lambda_0=\lambda(0)`$, $`v_m=\lambda_0^m`$. In (10) one has

```math
u=v_m\,T(v_m,mv_m),\qquad
       T=\exp\{(mv_m)T\,b(v_m T)\},\qquad
       b(u)=u^{-1}\log(\lambda(uc_+c_-)/\lambda_0).
```

The right side for T uses the analytic function $`b`$ from the last expression. Hence T is analytic in its two arguments near zero and $`T(v,0)=1`$. Subtract $`mD_0`$ from the cost. The result is analytic in those same two arguments: $`N(uc_+c_-)-D_0`$ vanishes at $`u=0`$. On setting the second argument to zero this analytic function is **exactly $`L(v)`$**. Equality along the given unbounded sequence, even to all exponential orders as specified, gives equality of all coefficients. Otherwise the first differing total degree d would contribute $`v_m^d`$ times a nonzero polynomial in m, with remainder $`O((1+m)^{d+1}v_m^{d+1})`$. Here $`\lambda_0`$ is common by §3. This proves Lemma 2.

Both $`\mathcal W`$ and L are unchanged by transposing S, even on our interpolations with small positive t. For $`\mathcal W`$ use the reversing switch in [D, §4–5], or swap $`x,y`$ in (3) and invert the transfer; this is anti-symplectic to the transposed area form. For L apply the just-proved extraction to the local stationary words, which are unchanged in value since each reversed word is a cyclic shift. No interpolation through actual billiards is necessary.

## 6. First and mixed responses

Take analytic directions with zero two-jet, denoting their first homogeneous parts by P and Q of degrees $`j,l\ge3`$, respectively. Here P,Q are polynomial names, no longer a marking. In mode notation write

```math
p(\xi,\eta)=P(a+\xi,a+\eta),\qquad
     q(\xi,\eta)=Q(a+\xi,a+\eta).
```

For any series f put

```math
A=(u\delta,\delta),\quad B=(\delta,u\delta),\qquad
     \mathcal E f=[f]_0(u\delta^2)+[f]_-(A)+[f]_+(B),
```

with zero mode written as a function of $`\zeta`$. Use subscripts $`+,-`$ instead of brackets for p and q when there is no ambiguity. The limits below are as $`t\to0,\rho=kt\to0`$; they hold coefficientwise and uniformly over the compact interpolations used below.

For the first variation one has

```math
t^{-j}\partial_P\mathcal W\longrightarrow-[p]_0,\qquad
      t^{-j}\partial_P L\longrightarrow-\mathcal E p .               \tag{11}
```

Suppose now P,Q are skew: $`P(x,y)=-P(y,x)`$, and likewise for Q. Set

```math
\begin{aligned}
    F&=-\partial_\eta q_+,\qquad G(\xi,\eta)=-F(\eta,\xi),\\
    H&=p_\xi F+p_\eta G .
 \end{aligned}
```

Then H is symmetric. The mixed responses are

```math
\begin{aligned}
    \tau t^{2-j-l}\partial_Q\partial_P\mathcal W
           &\longrightarrow-[H]_0,\\
    \tau t^{2-j-l}\partial_Q\partial_P L
           &\longrightarrow-\mathcal E H+
                    2F(B)(\partial_\xi-u\partial_\eta)p_+(B).
 \end{aligned}                                                        \tag{12}
```

Here are details. Add a parameter $`\gamma`$ in the P direction. On the total chart write
$`\alpha=t^2\tau\eta\,d\xi+dU+R_0\,d\gamma`$.
The corrected action differential has the extra term

```math
(R_0(\mathrm{end})-R_0(\mathrm{start})-f(\mathrm{start}))\,d\gamma,
              \qquad f=\dot S(tX,tY)
```

besides terminal minus initial normal one-form. The dot on S is partial. On the ordinary step, varying $`\lambda`$ also contributes $`J\partial_P\log\lambda`$ from the terminal form. This cancels the corresponding term in $`\partial_P N`$, giving

```math
\partial_P\mathcal W=R_0\circ\mathcal N-R_0-f=-[f]_0,\qquad
           [R_0]_r=[f]_r/(\lambda^r-1)\quad(r\ne0).                 \tag{13}
```

For the short step the endpoint forms cancel at fixed u since $`u`$ is held fixed in (8), so

```math
\partial_P L=R_0(A_+)-R_0(A_-)-f(A_-).            \tag{14}
```

The zero modes of $`R_0`$ cancel here. On smaller bidisks the remaining modes are $`-[f]_++O(t^{j+1})`$ by (13), since $`\lambda=t\Lambda`$. All evaluations are inside the large chart. More precisely the error operator on f is bounded by $`O(t)`$ in the mode norm of Lemma 1, with the same bound for its derivative with respect to bounded $`\Lambda`$: for $`r>0`$ the multipliers up to sign are $`(t\Lambda)^r/(1-(t\Lambda)^r)`$. The identity on modes first holds as germs, hence continues to these evaluations. Since $`t^{-j}f\to p`$, (11) follows.

For the Q direction, the chart responses satisfy

```math
\tau t^{2-l}(\partial_Q X,\partial_Q Y)\longrightarrow(F,G),\qquad
                 \partial_Q\Lambda=O(t^{l-2}).                     \tag{15}
```

Indeed in the divided equations and area of Lemma 1 the direct perturbation is $`O(t^{l-2})`$, so the implicit-function argument gives this bound for the variations of the unknowns in norm. In (6) the small modes gain one more t, as does D by the zero equation in (7): dependence of the zero logarithmic mode on a negative mode uses a positive mode, while the direct change of $`P_0,Q_0`$ and their chart variations are $`O(t^{l-1})`$. The $`\rho`$-term is regular with the same mode restriction. Thus the limiting changes of X and Y have strictly positive and strictly negative modes, respectively. The first mode change of X is zero. Differentiating full area yields for the limits, with the factor $`\tau`$ included, the divergence $`-q_{\xi\eta}`$. As $`[q]_0=0`$ by skew symmetry, the positive modes force the X change to be $`-\partial_\eta q_+`$; the negative modes force the Y change to be $`-\partial_\xi q_-`$, and its mode $`-1`$ vanishes by area at zero mode. This proves (15), including uniform convergence on smaller bidisks.

In particular $`\tau t^{2-j-l}\partial_Q f\to H`$. Differentiating the error operators after (14) gives only $`O(t)`$ in the scaled limit, by (15). From (8), the variation of w is $`O(t^{l-1})`$: the changes of the arguments on the right are multiplied by t. Hence

```math
\tau t^{2-l}(\partial_Q c_+,\partial_Q c_-)
                        \longrightarrow(-F(B),F(B)),
```

since $`G(A)=-F(B)`$. The term $`[p]_0`$ has no endpoint derivative, and $`p_-(\xi,\eta)=-p_+(\eta,\xi)`$. Inserting the endpoint changes into $`-p_-(A)-p_+(B)`$ gives the last term in (12). This proves both limits.

## 7. A strict inequality for sampling without replacement

The following step separates the skew parts. For a polynomial T use divided derivatives $`T_{i,j}(x,y)=[z^iw^j]T(x+z,y+w)`$, and write $`T^\top(x,y)=T(y,x)`$.

**Lemma 3.** Let P,Q be nonzero homogeneous skew polynomials with no pure terms. Let U be homogeneous symmetric of degree $`j+l-2`$, allowing zero, and put $`U^*(\xi,\eta)=U(a+\xi,a+\eta)`$. With $`a,\delta<0`$ and the notation of §6, the two identities

```math
[U^*+H]_0=0,\qquad
    \mathcal E(U^*+H)=2F(B)(\partial_\xi-u\partial_\eta)p_+(B)          \tag{16}
```

cannot both hold.

**Proof.** Let b,c be the largest smaller exponents among the mixed monomials in P,Q, respectively. Thus $`b,c\ge1`$. In a divided derivative of P with both indices positive the smaller index cannot exceed b; similarly for Q. Set $`d=b+c,\ h=d-1`$. Define as in [D, (16)]

```math
\mathcal B_i(x,y)=
   \sum_{\substack{\alpha+r=\beta+s=i+1\\\alpha,\beta,r,s\ge1}}
        \min(\alpha,\beta)\min(r,s)P_{\alpha,\beta}(x,y)Q_{r,s}(x,y).
```

The first identity of (16) gives $`U_{i,i}(a,a)=\mathcal B_i(a,a)`$ for all i. Indeed the zero mode of H contains only opposite-mode products, with the smaller exponent differentiated in each factor and a minus sign. Diagonal divided derivatives of the skew polynomials vanish there. By homogeneity the same equalities hold along the diagonal. For all $`i\ge h`$ they hold **everywhere**:

```math
U_{i,i}=\mathcal B_i .                     \tag{17}
```

In fact the identity [D, (18)] is

```math
\partial_{xy}\mathcal B_i=(i+1)^2\mathcal B_{i+1}
                  -(i+1)\sum_{r+s=i+2,\ r,s\ge1}rs P_{r,r}Q_{s,s}.
```

The last sum vanishes for $`i\ge h`$. Descend from large i, using the same relation without defect for $`U_{i,i}`$. A symmetric polynomial with zero mixed derivative and zero diagonal is zero. This proves (17).

Write $`P_1=\partial_\eta p_+`$, $`Q_1=\partial_\eta q_+`$, and set

```math
K=U^*+P_1^\top Q_1+Q_1^\top P_1 .
```

Expanding H gives $`U^*+H=K-Q_1\partial_\xi p_+-(Q_1\partial_\xi p_+)^\top`$. The last two terms are strictly positive and strictly negative in mode, respectively. By symmetry and the first identity of (16), the second identity reduces exactly to

```math
[K]_+(\delta,\eta)
                    =(\eta/\delta)Q_1(\delta,\eta)P_1(\delta,\eta).
                                                                    \tag{18}
```

Here $`\eta=u\delta`$; this is an identity of polynomials.

We compare the coefficient of $`\eta^h`$ in (18). For $`\alpha+r=d+k,\ \beta+s=d,\ k\ge1`$, consider the product of the divided derivatives $`P_{\alpha,\beta} Q_{r,s}`$ at $`(a,a)`$. Its coefficient in $`U_{h+k,h}`$ as furnished by (17) is

```math
W=\frac{d+k}{d}\,
             \mathbb E\{\min(A',\beta)\min(R',s)\},                 \tag{19}
```

where $`A',R'`$ are the counts in a uniform sample of d balls without replacement from $`\alpha`$ of the first color and r of the second. Indeed differentiate (17) for $`i=h`$ k times in x and divide by $`k!\binom{h+k}{k}`$. The numerator weights are $`\binom{\alpha}{A'}\binom r{R'}`$; their sum is $`\binom{d+k}{d}`$. This proves (19), with weight zero if a required index is zero.

The cross terms in K subtract $`\min(\alpha,\beta)\min(r,s)`$ precisely for opposite strict modes, since transposing a positive mode of p or q gives the negative of its opposite. If $`r\le s`$, then $`R'\le s`$ and $`A'\ge\beta`$, so $`W=\beta r`$, exactly the subtracted term when $`r<s`$. Equality $`r=s`$ gives zero divided derivative at the diagonal. Likewise for $`\alpha\le\beta`$. Thus only $`\alpha>\beta,\ r>s`$ remain. They force $`\beta=b,\ s=c`$ by maximality and $`\beta+s=d`$. On the right of (18) the same indices have weight $`bc`$. Consequently (18) requires

```math
\sum_{\alpha>b,\ r>c}
          (W-bc) P_{\alpha,b}(a,a)Q_{r,c}(a,a)
                      \delta^{\alpha+r-1}=0 .                       \tag{20}
```

But $`W>bc`$ for every such pair. Since $`A'+R'=b+c`$, the product inside (19) is $`\min(cA',bR')=bR'-d(R'-c)_+`$. Hence

```math
W=br-dr\,\mathbb E(1-c/(1+Z))_+ ,
```

where Z counts second-color balls among $`d-1`$ drawn from $`\alpha,r-1`$. This is size bias by one sampled second-color ball. At $`\alpha=b`$ one has $`W=bc`$ since $`A'\le b`$. Keeping r fixed, adding a first-color ball makes Z stochastically smaller by the random-order coupling. The first addition strictly decreases the displayed expectation: previously $`Z=c`$ has positive probability since $`r>c`$, and the added ball can displace a sampled second-color ball. Thus the strict inequality follows.

Finally for $`\alpha>b`$, $`P_{\alpha,b}(a,a)`$ is the coefficient of $`x^{j-b}y^b`$ in P times $`\binom{j-b}{\alpha}a^{j-b-\alpha}`$ when $`\alpha\le j-b`$, and is zero otherwise. Only that monomial can contribute. Its coefficient is nonzero by skew symmetry. The analogous statement holds for Q. Since $`a,\delta`$ have the same sign, all nonzero terms of (20) have one strict sign, with at least one term. This contradiction proves the lemma.

## 8. Reconstruction

For two tables in the comparison split the graph functions as $`S=W+\Delta,\ \widetilde S=\widetilde W+\widetilde\Delta`$ into symmetric and skew parts. The skew parts contain no pure terms. Their jets through degree two vanish, and the symmetric parts agree through that degree by §3.

If $`\Delta=\pm\widetilde\Delta`$, transpose one if necessary. A first nonzero symmetric discrepancy U would give $`[U(a+\xi,a+\eta)]_0=0`$ by integrating (11) on the straight segment between the two graph functions and using equality of $`\mathcal W`$. By homogeneity every $`U_{i,i}`$ then vanishes on the diagonal. Descending in i using the mixed derivative as in (17) gives $`U=0`$, a contradiction.

Otherwise let P,Q be the first nonzero homogeneous parts, of respective degrees $`j,l`$, of

```math
A_1=(\Delta+\widetilde\Delta)/2,\qquad
          A_2=(\Delta-\widetilde\Delta)/2.
```

Compare $`W+\Delta`$ first to $`\widetilde W+\Delta`$ by a straight segment, then to $`\widetilde W+\widetilde\Delta`$ using the square $`\widetilde W+\gamma A_1+\sigma A_2,\ |\gamma|,|\sigma|\le1`$. For each of $`\mathcal W,L`$, the difference in the second comparison is **half** the integral of the mixed response over the square: simultaneous sign reversal transposes the graph. By (12) it is $`O(t^{j+l-2})`$ coefficientwise. Thus as above (11) rules out a symmetric discrepancy of any lower order.

Take U to be $`\tau/2`$ times the degree $`j+l-2`$ term of $`W-\widetilde W`$, possibly zero. Multiply the vanishing differences by $`\tau/(2t^{j+l-2})`$ and take limits in (11)–(12). This gives precisely (16). Lemma 3 rules it out.

The analytic graphs therefore agree up to transposition. Along with the common normal form this yields the asserted identification by chart transport [C, §8]: match the periodic charts, allowing the anti-symplectic reversing switch if required, and propagate along the finite excursion. Compatibility at the second end is exactly equality of the graphs. The argument proves a statement about the marked dynamical germ; it does not require an inverse from a single layer of Farey data.
