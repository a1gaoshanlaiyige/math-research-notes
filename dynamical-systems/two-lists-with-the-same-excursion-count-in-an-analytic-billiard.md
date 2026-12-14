# Two lists with the same excursion count in an analytic billiard
## Successive scales of contact in the recovery of a marked germ

*Research draft. Not externally refereed or formally verified.*

> **导读**　原周期轨和一条最优接轨各自唯一，原周期轨双曲。用靠近这条周期轨的最长多边形，能否恢复接轨上的动力学？这里允许只看远行次数相同的多边形。例如，中央标号都取远行六次，三十次也行；停留总时间在整倍数的两侧各取一列。每列只留任意无界子列，每个留下的标号又只量它旁边一串更近的最长周长。结论是沿着两条轨道的解析辛动力学相同，允许整体反时，不是认出整张球桌。
>
> 远行次数大时，坏情形不是只有一次相切。两次停留之间的量可以比上一步更小，直到从两端传来的变化在中间相遇。每一层都有自己的放大倍数。我们只延拓固定阶系数，依次通过所有尺度，既不假定各正规形图有共同收敛半径，也不把极限中的各次停留当成独立旋钮。

### 1. The two tests

Let a bounded strictly convex planar billiard have regular real analytic boundary with positive parameter of period one. Denote by $`L_{P,Q}`$ the **maximum** perimeter of a Q-step inscribed polygon of winding P with parameter increments in $`[0,1]`$. Write $`\beta(P/Q)=-L_{P,Q}/Q`$, extended continuously and convexly on $`(0,1)`$.

Fix a reduced $`v=p/q\in(0,1)`$ with a unique maximizing orbit up to cyclic shift, hyperbolic. Assume that the increasing minimizing connection at v is unique modulo time and lift. In detail, write the lifted maximizing sites in increasing order as $`a_j`$, with $`a_{j+q}=a_j+1`$. One step advances p indices. We mean uniqueness of the minimum of excess negative length among connections z with

```math
 z_{iq+j}-ip\longrightarrow
 \begin{cases}
 a_{jp}& (i\to-\infty),\\
 a_{1+jp}&(i\to+\infty)
 \end{cases}
                   \qquad(0\le j<q).
```

Use the normalization of [T, §2] below, subtracting $`q\beta(v)`$ per q steps and identifying shifts by q steps with the corresponding lift. Other gap choices are equivalent. The assumption does not require uniqueness of all connecting trajectories.

Use $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. For an even integer $`d\ge2`$ and a sign $`\sigma`$, form the centers

```math
         A=dn+\sigma,\qquad P=pA+dh,\qquad Q=qA+db .                 \tag{1}
```

They are reduced by unimodularity and $`qP-pQ=d`$. At each retained center choose $`0<B<Q,\ PB\equiv-1\bmod Q,\ H'=(1+PB)/Q`$. A list for $`(d,\sigma)`$ consists **only** of

```math
                             L_{mP+H',mQ+B}                          \tag{2}
```

for any unbounded set of positive integers n, and for each such n any unbounded set of positive integers m. The sets may all differ.

**Theorem 1.** Either of the following tests determines the analytic symplectic dynamics as a germ along the periodic and connecting orbits, up to overall reversal.

* Use both signs of (1) for **one** fixed even $`d\ge4`$.
* Use the **same** sign for any two distinct fixed even integers $`d,d'\ge2`$.

In comparing two tables a difference $`O_{d,\sigma,n,C}(e^{-Cm})`$ for every $`C>0`$ suffices, without uniformity in n. Neither transversality nor a nonzero nonlinear coefficient of the periodic normal form is assumed.

The conclusion is an analytic diffeomorphism between neighborhoods of the compact marked sets carrying one onto the other and conjugating the collision maps symplectically, or conjugating one to the inverse of the other anti-symplectically. It is not a global shape theorem. By the designation of d as the excursion count we mean the **central** polygons, not their neighbors in (2). For $`d=2`$ the two signs give identical families up to reindexing, which explains the restriction in the first test.

**Dependencies.** We use the following companion arguments, especially their local inverse lemmas.

* [F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1, applied **at the centers**.
* [C, *Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), §§2, 8, and [T, *An inverse test at a tangent billiard connection*](an-inverse-test-at-a-tangent-billiard-connection.md), §§2–4, for localization, signs and graph conventions.
* [D, *A double Farey test for analytic billiards, even at a linear saddle*](a-double-farey-test-for-analytic-billiards-even-at-a-linear-saddle.md), §§4–7 for regular graphs and the zero-mode variation.
* [R, *Two regular rays at a tangent billiard connection*](two-regular-rays-at-a-tangent-billiard-connection.md), §§4–8, and [B, *Passing through a resonant ray of a billiard connection*](passing-through-a-resonant-ray-of-a-billiard-connection.md), §§4–6, for the one-sided polynomial tests.
* [J, *A four-excursion test for the marked germ of a convex billiard*](a-four-excursion-test-for-the-marked-germ-of-a-convex-billiard.md), §§2, 4–10 for the equal-slope averaging test, including its mixed term.

[J] uses three lists with counts 1, 2, 4; it leaves the first list to recover the periodic normal form and uses at most two consecutive singular edges. Here we remove the count-one observation, compare different waiting functions, allow arbitrarily long fixed strings of singular edges, and for the first test must also separate the term of homogeneity zero under a change of scale. For related work see [T, §1], including the announcement of Kaloshin, Leguil and Zhang; we have not compared with a full original manuscript of that announcement. No priority assertion is made.

### 2. Action and response

Use the canonical q-return chart

```math
 (X_0,Y_0)\mapsto(X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),\qquad
 I=X_0Y_0,\qquad \ell=\Phi(0),\quad \mu=e^{-\ell}\in(0,1),
 \qquad \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

Fix a common sufficiently large integer R for cutting the connection at $`-Rq,Rq+b`$. We omit the constant lift offset $`2Rp+h`$. On the excursion graph use

```math
 (I/w,w)\mapsto(u_0,J'/u_0),\qquad r=\log w,\quad s=\log(-u_0),
 \qquad dS=r\,dI+s\,dJ'.                                          \tag{3}
```

At the cut $`r=r_*,s=s_*,I=J'=S=0`$. Write $`a=-\exp(r_*+s_*)`$. The graph is analytic in $`I,r`$. For transversality it is regular in $`I,J'`$. At tangency it is regular instead in $`I,s`$ with $`K=S-J's`$. By [T, §2],

```math
 \begin{aligned}
 r&=K_I=r_*-M(s-s_*)+O(|I|+(s-s_*)^2),\\
 J'&=-K_s=MI+D_0(s-s_*)^\nu+
              O(I^2+|I(s-s_*)|+|s-s_*|^{\nu+1}),
 \qquad D_0,M>0,\quad \nu\text{ odd},\quad\nu\ge3 .
 \end{aligned}                                                     \tag{4}
```

Use the inversion and anti-symplectic switch of [R, §2] to take $`M\le1`$. This interchanges the two logs and the two actions. Each cyclic word used below agrees with its reverse up to a shift, so the operation preserves its stationary action and full symplectic exponent function. The ordinary normal gauge is $`Y_0\mapsto e^{g(I)}Y_0,\ X_0\mapsto e^{-g(I)}X_0`$; it adds $`g(I)`$ to r and subtracts $`g(J')`$ from s.

Put

```math
 \begin{aligned}
  k&=n-2R-\mathbf 1_{\{\sigma=-1\}},\qquad t=\mu^k,\\
  e_i&=e=\mathbf 1_{\{\sigma=-1\}}\quad(0\le i<d-1),\qquad
  e_{d-1}=1-e,\qquad x_i=a\mu^{e_i},\quad x_*=a\mu^e .
 \end{aligned}
```

Indices are cyclic; wait $`k+e_i`$ comes before edge i. We justify these balanced waits below. Replace k in the nonlinear waiting term by a variable T, taking $`T=k`$ on the measured sequence. At fixed t write

```math
 \begin{gathered}
  F_i(I)=I(\log(-I/t)-1+e_i\ell)+(T+e_i)\Omega(I),\\
  V_i(X)=\log(X/x_i)+(T+e_i)(\Phi(tX)-\ell).
 \end{gathered}
```

At closure $`I_i=tX_i,\ J'_i=tX_{i+1}`$. The equations and action are

```math
 \begin{aligned}
  V_{i+1}(X_{i+1})&=s_i-s_*+r_{i+1}-r_*,\\
  D_d=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q
      &=\sum_i(F_i(tX_i)-S_i) . 
 \end{aligned}                                                     \tag{5}
```

The equality to the measured expression for $`D_d`$ is for the physical value only. This is the primitive telescope of [T, (7)–(8)] with d cuts. At any positive small t on the regular patches obtained below the sum is stationary in the actions.

**Localization.** By [C, §2] a maximizing polygon makes d excursions tending to the given connection, separated by waits $`k_i`$ tending to infinity with sum $`dk+\sum e_i`$. This uses uniqueness, not transversality. Indeed the integer count of advances across the gaps is $`qP-pQ`$; each isolated advance limits to a minimizing connection, and two successive advances cannot remain at bounded time separation. The same telescope with these waits gives

```math
           I_i\sim a\mu^{k_i},\qquad
           D_d=-a\sum_i\mu^{k_i}(1+o(1)).                          \tag{6}
```

For the estimate at a tangency use $`|s_i-s_*|^\nu=O(|I_i|+|I_{i+1}|)`$ by (4), and substitute in $`K+J's`$ before estimating. Once a competitor with the balanced waits exists, (6) forces that multiset by strict convexity of the exponential on the integers. Indeed unbounded deviations have unbounded relative cost along a further sequence, and bounded nonoptimal deviations have a fixed relative gap. The multiset gives just one cyclic word since one wait differs from all the others.

**The observables.** For each retained n, (2) gives $`L_{P,Q}`$ exactly by continuity. Thus $`\beta(v),\beta'_+(v)`$ are known, and (6) for the balanced word gives $`\ell`$ by rate, then a by its leading coefficient $`-a\sum_i\mu^{e_i}`$. We choose constant gauges matching both logs, equal to each other if desired. At any sufficiently late center, once uniqueness and hyperbolicity are established, (2) gives its entire exponent function $`\phi_d`$ by [F, Theorem 1]. In particular we can compare at each such center

```math
                   \mathcal W_d=D_d+\int_0^{J_c}\phi_d(s')\,ds' ,   \tag{7}
```

as a series in the canonical action $`J_c`$ of that center. There is no claim of a common radius of convergence.

We need the following response for an interpolation of local graphs and normal forms, not of global tables. At fixed t, T and $`J_c`$,

```math
     \dot{\mathcal W}_d
       =\sum_i {\rm ct}\{(T+e_i)\dot\Omega(tX_i)-\dot S(tX_i,tY_i)\}. \tag{8}
```

Here $`tX_i,tY_i`$ are the two actions on the same excursion in its moving normal chart. The next chart uses the stable and reciprocal unstable scalings; $`{\rm ct}`$ extracts equal powers of the two normal coordinates. Dots on graph functions are partial derivatives at fixed arguments. On a singular graph evaluate $`\dot S`$ via the nonsingular generating function at its stationary auxiliary variable.

In fact [D, Lemma 4] proves (8) for fixed waits. For the extra term the wait exponent is the derivative of

```math
                     P_i(I)=(-\log t+e_i\ell)I+(T+e_i)\Omega(I).
```

With primitive $`Y_0\,dX_0`$ its terminal minus initial form is $`-I\,dP_i'`$, and $`d(P_i-I P_i')=-I\,dP_i'+\dot P_i\,d\gamma`$ for parameter $`\gamma`$. Thus $`\dot P_i`$ adds with the indicated plus sign. The remaining chart derivative is a coboundary with zero constant mode, as in [D]. Formula (8) applies also to the fictitious waiting functions when $`T\ne k`$.

### 3. An ordinary edge and a string of singular edges

At transversality, substituting $`S_1,S_2`$ into (5) gives the balanced competitor by the ordinary implicit function theorem, diagonal pivots $`1/x_i`$ at zero (use $`t,Tt`$). Every approaching solution with these waits has $`X_i\to x_i`$, hence uniqueness. The mixed derivative $`\kappa=S_{12}(0,0)`$ is negative. This sign follows by considering, not measuring, the single-excursion polygon as in [D, §3]. The transfer derivatives have top row $`(0,1)`$, bounded lower left entry and lower right asymptotic to $`1/(t\kappa x_{i+1})`$, by [D, (7)]. Their product has determinant one and trace tending to positive infinity. We defer the inverse calculation to §4.

**Weights at a tangency.** In (4) set

```math
  c=D_0^{-1/\nu},\qquad \tau=t^{1/\nu},\quad
  (I,J')=t(X,Y),\quad (r-r_*,s-s_*)=c\tau(U,W).
```

The regular coordinates are $`X,W`$. Analytically near bounded sets we have

```math
 \begin{aligned}
   Y&=MX+W^\nu+O(\tau W^{\nu+1}+\tau XW+tX^2),\\
   U&=-MW+O(\tau W^2+\tau^{\nu-1}X).
 \end{aligned}                                                     \tag{9}
```

Orders in such expansions refer to the indicated analytic ideals. Limiting values $`W_i^*=(x_{i+1}-Mx_i)^{1/\nu}`$ use the real odd root. Assign level $`j_i=0`$ to the regular edges with $`W_i^*\ne0`$. The other levels are:

* If $`M=\mu`$, just the edge from a to $`\mu a`$ has level one.
* If $`M=1`$, the $`d-2`$ edges from $`x_*`$ to $`x_*`$ have successive levels $`1,2,\ldots,m,m,\ldots,2,1`$, $`m=(d-2)/2`$. This string is empty for $`d=2`$.
* Otherwise all levels are zero.

Let m now denote the largest level (zero if none); the inner index m of (2) will not be needed. Define

```math
 D_*=\nu^m,\qquad u=\tau^{1/D_*},\qquad
 R_0=0,\quad R_j=(D_*+R_{j-1})/\nu,\quad \beta_j=u^{R_j}
                         \quad (1\le j\le m),\quad\beta_0=1 .         \tag{10}
```

Thus $`R_j-R_{j-1}=\nu^{m-j}`$, $`\beta_j^\nu=\tau\beta_{j-1}`$, and $`\tau/\beta_j^{\nu-1}\to0`$.

**Lemma 2.** At a tangency, the balanced competitor exists and is the unique maximizer up to shift for sufficiently large n. It is hyperbolic. At each edge $`W_i/\beta_{j_i}\to b_i\ne0`$. For level zero $`b_i=W_i^*`$; for $`M=1`$ each positive level consists of two opposite values, and for $`M=\mu`$ the one positive-level value is negative.

**Proof.** Any approaching balanced solution first has $`X_i\to x_i`$, bounded W's by (4), and $`W_i\to W_i^*`$. With $`T=k`$ the log equation in (5) gives

```math
     X_i-x_i=O\big(\tau(|W_{i-1}|+|W_i|)+(1+k)t\big).
```

For $`j_i\ge j\ge1`$, the adjacent levels are at least $`j-1`$. By induction the last bound and (9) give $`W_i^\nu=O(\tau\beta_{j-1})`$, hence $`W_i=O(\beta_j)`$. In this argument $`(1+k)t=o(\tau\beta_m)`$.

Put $`n_i^0=\max(\beta_{j_{i-1}},\beta_{j_i})`$, and substitute $`X_i=x_i+\tau n_i^0 A_i,\ W_i=\beta_{j_i}w_i`$. Divide the log equations by $`\tau n_i^0`$, the first graph equations by $`\beta_{j_i}^\nu`$ after canceling the base constants on positive levels. These are analytic near zero using u and $`Tu`$, since $`t/(\tau\beta_m)`$ has strictly positive integral u-order. At zero the log equations read

```math
         A_i=c x_i
         \left(\frac{\beta_{j_{i-1}}}{n_i^0}w_{i-1}
                     -M\frac{\beta_{j_i}}{n_i^0}w_i\right),         \tag{11}
```

with limiting ratios. On level zero the graph directly gives $`w_i=b_i`$. For $`M=\mu`$ the small edge i has

```math
                    b_i^\nu=-\mu ac(b_{i-1}+\mu b_{i+1})<0 .
```

Both neighbors here are negative, possibly the same edge. For $`M=1`$ each edge at level j has just one outer neighbor o of level $`j-1`$, even at the innermost pair. It gives

```math
                          b_i^\nu=-c x_* b_o .
```

This follows by substituting (11) in the divided difference $`X_{i+1}-X_i`$ in (9). All terms from neighbors of level at least j disappear. Thus all limiting roots are nonzero and successive pairs retain opposite signs. Eliminate the A's; the resulting triangular graph equations have nonzero diagonal. This proves existence by the implicit function theorem, and uniqueness by the estimates for every approaching solution and (6).

On the closed orbit the graph projections over both actions are regular and

```math
          m_i'=t S_{12,i}\sim-\frac{M c\tau}{\nu W_i^{\nu-1}},
          \qquad t\|\nabla^2 S_i\|=O(|m_i'|)=o(1).                  \tag{12}
```

Indeed $`\tau=o(\beta_{j_i}^{\nu-1})`$ handles the derivative errors in (9). As in [B, Lemma 2], the stable slopes in the action pairs satisfy

```math
 r_i'=\frac{m_i'}{V_{i+1}'-t S_{22,i}-t S_{11,i+1}-m_{i+1}'r_{i+1}'} .
```

The system contracts on a small box, with $`r_i'\sim x_{i+1}m_i'>0`$, and the reverse slopes for the unstable line are likewise $`O(|m_i'|)`$. The stable product tends to zero; the return is hyperbolic. All local assertions persist over compact interpolations preserving the leading terms of (9), with bounded analytic coefficients and common $`\ell,a`$. This refers only to the local solutions and maps. $`\square`$

**The first readings.** With $`b_*=x_*`$ for the repeated value, put

```math
 L(x,y)=\frac{c\nu}{\nu+1}(y-Mx)^{1+1/\nu}.
```

The next term in (6), after subtraction of $`-t\sum x_i`$, is

```math
 -t\tau\{ (d-2)L(b_*,b_*)+L(a,\mu a)+L(\mu a,a)+o(1)\}.             \tag{13}
```

Indeed $`X_i-x_i=O(\tau)`$; the leading action is stationary and the expansion via $`K+J's`$ gives L even if the root tends to zero. The nonlinear wait contributes only $`O(kt^2)`$. The sum in braces has positive limit, whereas at transversality the entire remainder is $`O(kt^2)`$. We recognize the case and $`\nu`$. In either test of Theorem 1 the two readings determine $`L(a,a)`$ and the off-diagonal sum separately: the multiplying factors for the former are $`(d-2)\mu^{e(1+1/\nu)}`$, distinct. Its vanishing detects $`M=1`$. Otherwise divide the sum by $`L(a,a)`$. The ratio is

```math
 z^{1+1/\nu}+|1+\mu-z|^{1+1/\nu},
 \qquad z=(1-\mu M)/(1-M)>1,
```

strictly increasing with M as $`1>(1+\mu)/2`$. This recovers M and then c, the latter also from the sum when $`M=1`$.

### 4. Recovering a transverse graph and its waiting function together

Here and below suppose the two tables have the same data in the sense of the theorem. At transversality split the pure coefficients of S equally by gauge as in [D, §2]. The linear terms are matched. At order $`t^2`$ of (5) a difference in $`\Omega`$ would contribute a multiple of $`k\sum_i x_i^2`$, not canceled by graph terms. More precisely, the limiting actions are stationary at the leading order and $`X_i-x_i=O((1+k)t)`$, so substitution at the limiting values has error $`O((1+k)^2t^3)`$. We thus have the same quadratic waiting term, and the two measurements then give the two values at $`(a,a),(a,\mu a)`$ of the symmetric quadratic graph discrepancy, both zero, as in (13) with exponent two. Thus the two-jets including $`\kappa`$ agree.

We give the short extension of the calculation of [D, §§4–7]. Write $`S=A+\Delta`$ for symmetric and skew parts, and use tildes for the second table. The degrees to compare are:

* first degree of $`\Omega-\widetilde\Omega`$;
* first degree of $`A-\widetilde A`$;
* $`j+l-2`$, where $`j,l`$ are the first degrees of $`(\Delta+\widetilde\Delta)/2,(\Delta-\widetilde\Delta)/2`$.

Use infinity for equality, and let N be their minimum. Suppose N finite. Vary the waiting function first, then A, and compare the skew parts at fixed symmetric graph and waits on the square with directions given by the two half-sums above and each parameter in $`[-1,1]`$. By reversal invariance the skew comparison is half the integral of the mixed derivative. If one direction vanishes, transpose if necessary and omit the square.

Use $`J_c=t^2\kappa z`$. The finite-jet computation of [D, (8)–(13),(15)–(17)] holds for this fixed cyclic length. In fact the two action charts on adjacent edges are related by (5) with the next normal variable multiplied by $`t\Lambda_i`$ and its companion by the reciprocal. Elimination of positive Y and negative X modes and the area equation are per edge. At $`t=kt=0`$ one has $`X_i=x_i+\xi,\ Y_i=x_{i+1}+\eta,\ z=\xi\eta`$; the coupling to the next edge disappears, with local pivots $`1/x_i,\kappa`$. Thus the same implicit calculation holds on the finite product. In particular the leading first responses to graph and waiting changes of degree N in (8), divided by $`t^N`$, are respectively bounded and, for the waits, at $`z=0`$ equal to

```math
                 c_N\sum_i(k+e_i)(x_i^N+o(1))+o(1), 
```

where $`c_N`$ is the discrepancy at that degree. The mixed comparison is $`O(t^N)`$ by [D, (17)]. As all $`x_i`$ are strictly negative, $`c_N=0`$; the remaining wait comparison is negligible at this scale, including at each fixed order in z.

Consequently, writing U for the symmetric discrepancy at degree N and P,Q for the first skew directions when $`N=j+l-2`$, the graph comparison gives

```math
 \begin{aligned}
 E_h(x,y)&=U_{h,h}(x,y)-(2/\kappa)\mathcal B_h(P,Q)(x,y),\\
 0&=(d-2)E_h(x_*,x_*)+2E_h(a,\mu a),\qquad h\ge0 .                 \tag{14}
 \end{aligned}
```

The first term uses divided derivatives, the second the mixed expression [D, (16)] (omit it at lower degree). These are symmetric polynomials of degree $`N-2h`$ or zero. When the signs are the same, subtract the two readings. For a common d with both signs take the difference and use $`1-\mu^{N-2h}\ne0`$ unless the degree is zero, in which case (14) itself kills the constant. Thus all $`E_h`$ vanish at $`(a,a),(a,\mu a)`$. This contradicts [D, Lemma 5] in the mixed case and the descending divided-derivative test there otherwise. This proves recovery at transversality, by [C, §8].

### 5. Moving an area test through all the contact scales

Assume now (4), with $`(\ell,a,M,\nu,c)`$ matched as above. The limiting angular averages on a positive-level edge require a continuation. We give the coefficient argument; taking a nonzero action in an actual normalizing chart and sending n to infinity there would not be justified.

Use $`J_c=ct\tau Z,\ Z=-v_0^{\nu+1}`$, where $`v_0`$ is an auxiliary variable unrelated to the rotation number. The two normal coordinates along the Laurent variable $`\zeta`$ are

```math
               \xi=v_0^{(\nu+1)/2}\zeta,\qquad
               \eta=-v_0^{(\nu+1)/2}/\zeta .
```

Brackets denote coefficients in $`\zeta`$; the operators $`[\,]_\pm`$ keep the strictly positive and negative parts with their powers. Put $`\partial=\zeta\partial_\zeta`$. Initially all operations in $`v_0`$ are formal at zero for physical t.

**Lemma 3 (passage through the levels).** Consider the normal charts of the word, in $`X,Y,U,W`$ with $`dX\wedge dU=d\xi\wedge d\eta`$, and an interpolation as in Lemma 2. The following procedure is valid for constant-mode identities from (8) and their first graph derivatives.

1. Clear the powers specified below and expand at $`v_0=0`$ and then $`u=0`$, with u as in (10); T is independent. Vanishing on a measured subsequence $`T=k`$ at every order of $`v_0`$ implies the zero formal identity with polynomial coefficients in T.
2. Continue successively through $`v_0`$ comparable to $`\beta_j`$, for $`j=m,m-1,\ldots,1`$, at each fixed u-order. At the last end put $`u=0`$ with $`v_0`$ retained formally. The chart on each edge then gives the constant-mode tests using

```math
 \begin{gathered}
  W=u_1+B_1\zeta+C_1/\zeta,\qquad
  H={\rm ct}\,W^\nu=x_{i+1}-Mx_i,\qquad
                   C_1[W^\nu]_1=Z,\\
  U=-MW,\quad
  X=x_i-[W^\nu]_+/M,\qquad Y=x_{i+1}+[W^\nu]_- .                    \tag{15}
 \end{gathered}
```

The scale of the Laurent variable does not matter. Regular edges use the germ from $`Z=0,\ u_1=H^{1/\nu}`$. For $`M=\mu`$ the sole small edge uses the negative node of [B, §4]. For $`M=1`$, each positive level can use any nodal angle of [J, (12)], with opposite means and equal $`B_1C_1`$ on its two edges. In particular **all pairs can use the same angle** with the same scaling.
3. For $`M=1`$ use also a variation by a polynomial plus $`O(\tau)`$ in the scaled graph generator [J, (5)]. After multiplication by $`v_0^\nu`$, the differentiated charts admit the same passage. At the end one gets the corresponding derivative of the one-edge test of [J, §5], not just the derivative of its unperturbed evaluation formula.

All assertions about interpolation are uniform on fixed compact parameter boxes. An explicit positive power of $`\tau`$ left over in a scaled analytic test kills that term at the last end, even with such a chart derivative after the indicated clearing.

**Proof.** We describe a finite succession of charts for the two small parameters. To avoid using formal substitution at an infinite argument, we check both ends of each change of scale. For $`j=0,\ldots,m-1`$ use the corner

```math
       u=P Q,\qquad v_0=P^{R_j}Q^{R_{j+1}},
```

and for $`j=m`$ use $`u=P,\ v_0=P^{R_m}Q`$. Here P,Q are local parameters, not a marking. At corner j write

```math
 \begin{aligned}
 m_i&=\begin{cases}\beta_{j_i}&j_i\le j,\\v_0& j_i>j,\end{cases}
       & n_i&=\max(m_{i-1},m_i),\\
 \epsilon_i&=(v_0/m_i)^{(\nu+1)/2},&
       p_i&=\tau/m_i^{\nu-1},\qquad
       l_i=\sqrt{p_i p_{i+1}}\,\Lambda_i .
 \end{aligned}                                                       \tag{16}
```

The maximum means the larger monomial for small positive parameters, i.e. use the smaller adjoining level, breaking ties arbitrarily. It does not denote taking maxima in analytic formulas. The square root denotes $`\tau/(m_i m_{i+1})^{(\nu-1)/2}`$. All $`\epsilon_i,p_i,l_i/\Lambda_i`$ have nonnegative powers, the last two vanish at the corner. So do the ratios $`\tau n_i/m_i^\nu,\tau n_{i+1}/m_i^\nu`$ **except** where the next outer level supplies the leading difference (11). In particular these ratios always have nonnegative powers: at the first level inside the division they use $`\tau\beta_j/v_0^\nu=(\beta_{j+1}/v_0)^\nu`$. We also have $`t/(\tau n_i)`$ of strictly positive order. These facts follow directly from (10).

Use the following normalizations, suppressing i on the right when clear:

```math
 \begin{aligned}
 X_i&=x_i+\tau n_i A_i+m_i^\nu\epsilon_i \mathsf X_i,&
 Y_i&=x_{i+1}+\tau n_{i+1}A_{i+1}+m_i^\nu\epsilon_i \mathsf Y_i,\\
 W_i&=m_i(u_i+\epsilon_i\mathsf W_i),&
 U_i&=m_i(u_i'+\epsilon_i\mathsf U_i).
 \end{aligned}                                                       \tag{17}
```

All four sans-serif variables have zero constant mode, $`[\mathsf X_i]_1=1`$. The next chart uses $`\zeta\mapsto l_i\zeta`$. At physical parameters these are the normal charts transported around the closed orbit, with reciprocal gauges on the two coordinates to normalize the first mode. The product of $`l_i`$ is $`\exp(-\phi_d(J_c))`$. Only the normalized series are used, as in [B, Lemma 2]. Here
$`m_i^{\nu+1}\epsilon_i^2=v_0^{\nu+1}`$ is essential.

**Equations at a corner.** Eliminate positive Y and negative X modes in the transfer. For $`r\ge1`$ this gives

```math
 \begin{aligned}
 [\mathsf Y_i]_r&=p_i\Lambda_i l_i^{r-1}[\mathsf X_{i+1}]_r,\\
 [\mathsf X_{i+1}]_{-r}&=p_{i+1}\Lambda_i l_i^{r-1}[\mathsf Y_i]_{-r}.
 \end{aligned}                                                       \tag{18}
```

Use the mean log equation divided by $`\tau n_{i+1}`$; positive modes $`r\ge1`$ of $`V_{i+1}(Y_i)`$ divided by $`\tau m_i\epsilon_i`$; and negative modes $`-r,\ r\ge2`$ of $`V_{i+1}(X_{i+1})`$ divided by $`\tau m_{i+1}\epsilon_{i+1}`$. The other side is $`c\tau(W_i+U_{i+1})`$ in the corresponding chart. In place of the missing negative first modes use

```math
                    {\rm ct}\,(\partial\mathsf X_i)\mathsf U_i=-1,   \tag{19}
```

the integrated area identity [B, (14)] after the normalizations (17).

These equations have no singular divisions. For example a positive Y mode carries $`\tau m_i\epsilon_i`$ by (18). At total mode at least two one has an extra factor $`l_i`$ or another positive mode factor. In the positive log equation the term with the next U carries $`p_{i+1}\Lambda_i l_i^{r-1}`$, and in the negative log equation one has the reverse bound. A nonconstant product contributing to a mean uses both signs, hence its division is harmless since $`m_i\le n_{i+1}`$. The analytic waiting correction in $`V`$ comes with t. Subtract the base constants and divide the mean graph equations (9) by $`m_i^\nu,m_i`$ respectively; divide the nonconstant parts by these same factors times $`\epsilon_i`$. In the first equation the base difference on level zero is retained. In particular $`\tau X W/m_i^\nu`$ has the small multiplier $`p_i`$. Each nonconstant part has at least one $`\epsilon_i`$, by (17) before elimination. This also proves that an explicit variation of the scaled graph analytic in $`X,W`$ costs at most $`m_i^{-\nu}`$ before solving the linearized equations. Multiplication by $`v_0^\nu`$ clears it. No such variation acts explicitly on the log or area equations.

At the corner the limiting system is triangular. Mean log equations give (11) with $`m_i,n_i,u_i`$ in place of $`\beta_{j_i},n_i^0,w_i`$. The U equations give $`-M`$ times the W variables. All positive $`\mathsf Y`$ and negative $`\mathsf X`$ modes vanish, as do modes of $`\mathsf W`$ of absolute index at least two. The area gives $`[\mathsf W_i]_{-1}=1/M`$ and the positive first log equation gives $`\Lambda_i=c x_{i+1}[\mathsf W_i]_1`$. With $`w'=u_i+\epsilon_i\mathsf W_i`$, the two remaining pivots are

```math
           {\rm ct}\,(w')^\nu=H_i,\qquad
                  [(w')^\nu]_1/\epsilon_i=-M ,                      \tag{20}
```

the second a polynomial after division. Here $`H_i=b_i^\nu`$ on levels $`\le j`$: use (11) from the outside in. On levels $`>j`$ it is zero. The remaining negative $`\mathsf Y`$ and positive $`\mathsf X`$ modes are then determined by the graph. At $`\epsilon_i=0`$ the diagonal pivots are $`\nu b_i^{\nu-1}\ne0`$; at $`\epsilon_i=1,H_i=0`$ choose the nodes described below. The latter are regular. In computing the area pivot the unknown negative X modes and the high W modes are already assigned, so its linearized coefficient is $`-M`$.

For the measured end $`j=m`$, all $`\epsilon_i`$ vanish at the corner. For fixed u-order or fixed $`v_0`$-jet as appropriate, the normalized equations have the indicated formal solution. Here are details linking these statements to the true charts. For each finite total degree in $`\xi,\eta`$ use (18) and (19) as in [B, Lemma 2], retaining the integrated area one degree farther before the divisions of (17). Equivalently at $`j=m`$ use the powers of $`Q^{(\nu+1)/2}`$: the normalized nonconstant modes of index r start at degree $`|r|-1`$ for $`r\ne0`$, and scalars have even powers. These restrictions are preserved by the equations and division of the area by the squared radius. Indeed a product using r units of Fourier index needs at least that degree before dividing out one radius, and area products pair opposite indices. At the last order the area term involving the new negative first mode has the fixed first X mode. The resulting triangular linearization is invertible at $`P=Q=0`$ at each finite jet. The solution is analytic in P at each such jet, also using $`Tu`$ as parameter where T occurs (the factors above still have nonnegative powers; the mean wait division has order at least $`D_*(\nu-1)-R_m`$). At degree zero the physical means agree by Lemma 2. At degree one the stable slope is $`p_i\Lambda_i`$ by (18), giving the limiting value in (20) by (12); the reverse slope and area identify the other column. Higher new degrees enter linearly with invertible limiting matrices, so the actual formal normal charts give these jets. This argument applies to the normalized charts, not to the logarithm of their multiplier.

At all corners, for a fixed monomial in P,Q only finite Laurent support in $`\zeta`$ occurs. The constant system just computed has that property. At higher orders the forcings use only known finite terms, since the powers $`l_i^{r-1}`$ have growing order, all nonconstant action deviations in (17) have positive order, and (9) has polynomial coefficients at each order in $`\tau`$. The linearization of the constant system preserves finite support: first (18), the U relation, then the high W modes, (19), (20) in order of levels, and finally the other action modes and scales. Thus the corner equations have unique formal expansions for the chosen branches. For the differentiated charts solve the linearized system after the indicated clearing, with the undifferentiated charts solved first. T occurs polynomially at each order; in particular no T appears in the leading system.

For an identity with analytic scaled tests, vanishing at each physical t as a series in $`v_0`$ now implies vanishing of the first corner expansion $`j=m`$. For fixed $`Q`$-degree the expansion in P converges with parameter $`Tu`$ near zero, allowing fixed finite powers of T outside. Upon substituting $`T=k`$, a first nonzero polynomial in k cannot be canceled at $`u=\mu^{k/(\nu D_*)}`$ by the higher-order remainder, bounded by one more power of u times a polynomial in k. Thus all coefficients vanish identically in T. This uses the response differences, not an assertion of analyticity of $`\phi_d(0)`$ through $`u=0`$.

### 6. Passing between consecutive corners

We continue the proof of Lemma 3.

Fix $`j\ge1`$. Between corners j and $`j-1`$ use

```math
                  v_0=u^{R_j}z,\qquad 0<|z|<\infty .
```

For the moment use (16) of corner j. Expand formally in u, with z away from zero and infinity. The preceding leading system changes only as follows. On level j,

```math
       \epsilon_i=z^{(\nu+1)/2},\qquad H_i=b_i^\nu .
```

The presence of level j in the mean log equations for neighboring edges can affect their A's but no lower pivot, since the associated graph differences for deeper levels have coefficient tending to zero. All other levels retain their corner pivots. Thus at each u-order only a finite Laurent system must be continued. Its coefficients are obtained from these leading solutions and their linearizations, with Laurent monomials in z.

Write the two scalar equations on level j as

```math
 \begin{gathered}
 w'=u_1+B\zeta+C/\zeta,\quad C=\epsilon_i/M,\quad
 \mathcal H={\rm ct}\,(w')^\nu=b_i^\nu,\quad
 \mathcal Z=C[(w')^\nu]_1=-z^{\nu+1}.
 \end{gathered}                                                       \tag{21}
```

Start with small positive z. Increasing z to infinity on the real branch takes $`w'/z`$ (up to Laurent rescaling) to the node with the sign of $`b_i`$, by [R, §6], [B, §4]. When $`M=1`$ use also the complex continuations of [J, (12)–(14)] to any node. To spell this out, for $`w'/z`$ the pair of values in (21) becomes $`(b_i^\nu/z^\nu,-1)`$. With mean U and product of the two extreme coefficients B' for this rescaled polynomial, set $`s=B'/U^2`$. Then $`\mathcal H=U^\nu h_0(s),\ \mathcal Z=U^{\nu+1}g_0(s)`$ for the polynomials in [J, §4]. Continue

```math
                  U^{\nu+1}=-1/g_0(s),\qquad
                    z^\nu=b_i^\nu/(U^\nu h_0(s))
```

along a path avoiding the finite exceptional set before the endpoint. Each zero of $`h_0`$ and also infinity gives a nodal angle; there $`U,B'`$ are regular coordinates for the two equations, by the simple Legendre zeros and nonzero adjacent values in [J, (14)]. The second edge of this level uses the opposite mean and the same product, so the same z works on it. There are no further moving pivots. For different levels the values $`b_i^\nu`$ differ by a positive common factor on the pair after ordering their signs. Consequently using the same scaled paths (rescale z by $`|b_i|`$) obtains identical endpoint representatives.

We justify that this is a passage of the **identities**. Near $`z=0`$ in corner j we have $`z=Q^{R_{j+1}-R_j}`$, or $`z=Q`$ when $`j=m`$; substitute $`P=u/Q`$, or $`P=u`$ respectively. A fixed u-order is a Laurent series with finite pole in the root of z. It is the expansion of the coefficient just described. Indeed at order zero the leading solution is analytic by the two simple pivots at zero and the other fixed pivots. At later orders the forced linearization is invertible at zero and only finite poles enter from the change of monomials. Equivalently, after fixing the u-order, elimination (18) and the high-mode equations give finite Fourier support even before summing in Q: $`l_i`$ has positive u-order, the leading W support is bounded by one, and any appearances of the action deviations from a level-zero edge now carry a positive u-order from $`v_0`$. Thus the formal coefficient must be the unique Laurent expansion of the continued solution.

At the other end switch to the normalization (16) of corner $`j-1`$. The changes of the $`m_i,n_i`$ and of $`\epsilon_i`$ are powers of z, with no u-powers. They give the corresponding monomial rescalings of (17) and (18); in particular the mode-one normalization is restored by an independent scalar dilation of $`\zeta`$ at each affected phase. Such a dilation has no effect on constant modes. Explicitly the physical first X mode in (17) is $`m_i^{(\nu-1)/2}v_0^{(\nu+1)/2}`$, so when $`m_i`$ changes by a factor z, dilate the argument by $`z^{(\nu-1)/2}`$ and change the next-step multiplier by the ratio of the dilations at the current and next phases. This is exactly the rescaling used for (21) with $`C`$ fixed to $`1/M`$ at the new node. Mean equations for the A's rescale using the changed $`n_i`$.

In corner $`j-1`$ we have $`z=P^{-(R_j-R_{j-1})}`$, $`Q=u/P`$. The u-coefficients at this end are meromorphic at the inverse root of z by the same argument, now using the regular nodal pivots. They give the formal expansion of that corner, by uniqueness of the leading branch and the forced linearization. A zero identity through all u-orders therefore gives a zero identity there: undoing the substitution is injective, as for fixed Q-degree all P-coefficients are read in the Laurent series. These arguments work for the linearized systems and for integrations over the interpolation boxes as well: the leading pivots and the continuation path are independent of the interpolation, and at each fixed order only finitely many further operations are used. Iterating reaches corner zero. This is why an estimate on the physical central radii is unnecessary.

For $`m>0`$ put $`P=0`$ in corner zero, so $`u=0`$ but $`v_0=Q^{R_1}`$ remains. For $`m=0`$ put $`P=0`$ in the only corner, with $`v_0=Q`$. In both cases every $`p_i,l_i`$ vanishes. The mean action corrections disappear, and (18) kills positive Y and negative X modes to **all** orders. High log modes force W to have only indices $`0,\pm1`$, by the extra factors in §5. Equation (9) now gives (15), including the product relation by (19). On a positive level $`W/v_0`$ has exactly its nodal values, up to choice of Laurent scale, since the two equations for this normalized polynomial no longer involve $`v_0`$. The mean and first-mode equations on regular edges are nonsingular at $`Z=0`$.

For the differentiated equations after dividing back by $`v_0^\nu`$, the endpoint is legitimate over Laurent series in $`v_0`$. It leaves precisely the variation of the scaled graph at fixed means of X,Y, no negative X or positive Y, no positive W mode above one and no negative U mode below minus one, with constant area and the chosen first X mode. These are the one-edge equations of [J, (15)–(17)]. The deformation need not preserve the simple trigonometric form of W; it is the **base** that has this form. The factor $`v_0^\nu`$ had cleared every explicit pole in u at every corner since $`v_0/m_i`$ has no negative powers. This proves Lemma 3. $`\square`$

### 7. Separating the two readings

We give the elementary separation step before applying the identities. The needed expressions E are homogeneous of weight N for weights $`\nu,\nu,\nu+1`$ on $`x,y,Z`$, in the sense of the scalings of (15). They are rational in the mean and extreme-coefficient product of W and $`y+Mx`$, regular at the nonsingular base angles in use. They are analytic in Z at zero on regular rays $`H=y-Mx\ne0`$. On $`H=0`$ the evaluated expression is polynomial in $`y+Mx`$, with finite Laurent powers of $`v_0`$. The two possibilities are:

* $`M<1`$, with E the polynomial average of [R, (14)–(15)] using the negative node of [B] if $`M=\mu`$.
* $`M=1`$, with E the symmetric single or mixed expression of [J, (19)]. Opposite means and exchange of x,y give equal evaluations. The stated polynomial and regularity properties in this case follow from [J, §§5, 8]: the linearized pivots use only the base angular data, not $`y+x`$. Symmetry refers to simultaneous swap and change of mean sign.

Suppose for each list

```math
         (d-2)E(x_*,x_*,Z)+E(a,\mu a,Z)+E(\mu a,a,Z)=0 .             \tag{22}
```

When $`M=1`$ use the same nodal choice on every pair of diagonal edges. Suppose the identities hold for all such choices in Lemma 3.

**Lemma 4.** The diagonal term at $`(a,a)`$ and the sum of the other two terms in (22) vanish separately. For equal slope the diagonal assertion holds at every nodal angle and the off-diagonal terms vanish individually.

**Proof.** For the same sign and different counts subtract (22), then use homogeneity if $`x_*=\mu a`$. At equal slope the off-diagonal terms agree.

For a common count with both signs we have $`E(a,a,Z)=E(\mu a,\mu a,Z)`$. The weight convention means that a coefficient of $`v_0^s`$ in a reading on the diagonal scales by $`\mu^{(N-s)/\nu}`$. Thus only $`s=N`$ can remain. If $`M<1`$, the diagonal is regular and this coefficient requires $`N=(\nu+1)h`$ for an integer h. If $`M=1`$, the two equal off-diagonal evaluations are regular, so (22) implies the same restriction. Otherwise there is nothing to prove.

Let $`E(a,a,Z)=c' Z^h`$, initially choosing the outer real node at equal slope. The off-diagonal sum then equals $`-(d-2)c'Z^h`$. Continue these identities along the negative Z-axis. Regular terms continue by the sector argument [R, §6] on the side of the sign of H. A nodal term uses just its scaled representative. At equal slope the mixed expression, being defined by the linearization at the same nonsingular angular pivots, continues as well. Scale both x and y by a factor $`s'>0`$, keeping $`Z=-1`$; this amounts to evaluating the original terms at $`Z=-(s')^{-(\nu+1)/\nu}`$ and multiplying by $`(s')^{N/\nu}`$. Let $`s'\downarrow0`$. Each of the d terms in (22) tends to the **same** value at $`x=y=0`$: each reaches the outer positive or negative node, and the two agree since multiplying the means and Laurent arguments by minus one in the homogeneous evaluation gives the sign $`(-1)^N=1`$ at fixed Z. In particular the common value is $`c'(-1)^h`$. Equation (22) forces $`c'=0`$. At equal slope (22) then forces zero at every other node, because the regular terms are independent of that choice. This proves the lemma. $`\square`$

### 8. Simultaneous inversion at a tangency

Use weight $`\nu`$ for I and one for $`s-s_*`$ in K. For $`M=1`$ use the generator of [J, §2] instead:

```math
 L=I+J',\quad \omega=(s-r)/2,\qquad
 \mathcal D=S-r_*L-\omega(J'-I),\qquad
 \mathcal D=-D_0\omega^{\nu+1}/(\nu+1)+\text{higher weights},        \tag{23}
```

where $`r_*=s_*`$ and the weights of $`L,\omega`$ are $`\nu,1`$. Write $`L=t\Gamma,\ \omega=c\tau w`$. In scaled units divide the physical generator by $`ct\tau`$ after subtracting the linear terms if necessary. Its limit in (23) is $`-w^{\nu+1}/(\nu+1)`$. The relation between $`X,W`$ of (9) and $`\Gamma,w`$ is regular by [J, (5)]. Reversal in (23) just negates $`\omega`$.

Make the formal normalizations of [R, §8] or [J, §2]. For $`M<1`$ the gauge direction at weight $`\nu j,\ j\ge2`$, is a multiple of
$`(MX+W^\nu)^j-X^j`$. Remove it by normalizing, for instance, the pure $`W^{\nu j}`$ coefficient. For $`M=1`$ remove the coefficient of $`\Gamma^{j-1}w^\nu`$ there, respecting reversal. Through each fixed order these are actual finite analytic gauges, without changing the waiting function or the observables. We will use convergence only after all orders agree.

Let $`N_w`$ be the first weight of $`\Omega-\widetilde\Omega`$, or infinity for agreement. If finite it is $`\nu l`$ with $`l\ge2`$. Define $`N_g`$ as follows:

* For $`M<1`$ take the first weight of $`K-\widetilde K`$.
* For $`M=1`$ split (23) into even and odd parts $`A+\Delta`$. Put

```math
      N_g=\min\{N_A,N_P+N_Q-(\nu+1)\},
```

where $`N_A`$ is the first weight in $`A-\widetilde A`$ and $`N_P,N_Q`$ those of $`(\Delta+\widetilde\Delta)/2,(\Delta-\widetilde\Delta)/2`$, respectively.

Use infinity for missing terms throughout. All individual graph discrepancies just used begin above weight $`\nu+1`$. Suppose $`N=\min(N_g,N_w)<\infty`$. First compare the waits at fixed graph. Next compare the generating functions at fixed waits, using the two stages and the square of §4 for equal slope. Normalizations can be made through arbitrarily high finite order before comparing. If a skew direction vanishes formally, choose the matching orientation, normalize to an order above N and use a straight comparison for any remaining higher terms.

Divide the difference in (7) by $`\tau^N`$, multiply by $`v_0^\nu`$, and use (8) and Lemma 3. In particular the comparison is taken on the response **before** expanding at the final angle. Every first variation of weight $`N'`$ uses an analytic scaled test after removing $`\tau^{N'}`$. For an equal-slope mixed variation the two physical factors give $`\tau^{N_P+N_Q}`$, but the variation of the chart uses the generator divided by $`ct\tau`$, giving the net factor $`\tau^{N_P+N_Q-(\nu+1)}/c`$. This is exactly the differentiated test allowed in Lemma 3. Consequently all terms strictly above the comparison weight disappear at the last corner. The chart first-mode gauge has no effect on constant terms.

Divide back by $`v_0^\nu`$. If $`N=N_w`$, let $`c_w I^l`$ be the leading waiting discrepancy. Its contribution is

```math
                         c_w\sum_i(T+e_i)x_i^l ,
```

because each limiting X has no negative modes and constant mode $`x_i`$. Every surviving graph expression is independent of T by (15) and the endpoint derivation in §6. We have a polynomial identity in T by Lemma 3. Its linear coefficient cannot vanish since $`\sum x_i^l\ne0`$. Thus $`N=N_g<N_w`$.

For $`M<1`$, let P be the polynomial at weight N, meaning that the physical difference evaluated at $`I=tX,\ s=s_*+c\tau W`$ starts with $`\tau^N P(X,W)`$. The remaining comparison is (22) with

```math
             E(x,y,Z)={\rm ct}\,P\big(x-[W^\nu]_+/M,W\big) .        \tag{24}
```

Here $`\dot S=\dot K`$ at stationarity with $`I,J'`$ fixed. If $`M\ne\mu`$ all edges are regular in the limiting test. Lemma 4 gives [R, (13)], so [R, Proposition 3] leaves only the removed gauge direction. If $`M=\mu`$, Lemma 4 gives [B, (18),(20)] with precisely its negative node and regular opposite ray. The polynomial separation and wave argument [B, §§5–6] yield the same contradiction.

For $`M=1`$ use polynomials P,Q of weights $`N_P,N_Q`$ when their mixed term occurs, and R of the even difference at weight N, in the scaled arguments of (23). The mixed comparison uses half the integral over the square, with the limiting variation independent of the interpolant. Thus (22) holds with

```math
                      E=G_R+(2/c)B_{P,Q},                          \tag{25}
```

omitting the mixed term if its weight is higher. Here $`G_R`$ is the constant mode of R at (15) in the limiting variables of (23), and $`B_{P,Q}`$ its bilinear counterpart, the first variation of $`G_P`$ in scaled direction Q at fixed action and means as defined by [J, §5]. This is [J, (19)] with the same coefficient and sign, since varying $`\mathcal D`$ at stationarity varies S by the same amount. The paired levels give equal diagonal terms by the symmetry of (25), with opposite means on each pair. By Lemma 3 one can choose the same angle throughout, as required by (22).

Lemma 4 gives the hypotheses of the algebraic test [J, §§6–10]. Indeed the regular zero extends along both planes $`y=\mu x,\ x=\mu y`$ as a rational identity by scaling and the nonsingular change of angular coordinates. At a fixed nodal angle $`H=0`$, the coefficient of ordinary degree j in $`x+y`$ scales as $`v_0^{N-\nu j}`$; since $`2a\ne0`$, the diagonal identity kills all those coefficients separately. Thus one has the entire nodal test, not only its value at the equator. The unmixed case is impossible by [J, §7], and the mixed case by [J, (21)–(23), Lemma 4] with the two gauge exponents excluded. This rules out all finite N.

The waiting functions therefore agree analytically. The normalized graphs agree formally up to one overall reversal. As in [R, §8], on any regular ray $`I=-\tau^\nu,\ J'=-d_0\tau^\nu`$ with $`d_0>0,\ d_0\ne M`$, the difference of projected first derivatives before gauge normalization is analytic in $`\tau`$. Its series equals the one-variable formal gauge derivative at $`-\tau^\nu`$, up to the direction of comparison: on that ray the scaled root is simple, so agreement to arbitrarily high weight gives agreement through arbitrarily high ordinary order there. This proves convergence of the gauge in I. It matches the analytic germs in nonsingular graph coordinates. Transport around the periodic phases and out along the excursion and its tails as in [C, §8] now gives the asserted conjugacy. $`\square`$

No bound uniform in d or in the sets of retained indices was used. In particular the passage through finitely many scales here does not assert recovery from a single sequence with d tending to infinity.
